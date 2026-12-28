classdef RegistrationCorrection < MovieProcessing
    % Corrects failed frames of a registered movie:
    %   1. re-registers them on temporally averaged data, with increasing
    %      window sizes (see retry_failed_frames)
    %   2. interpolates the warps of those that still fail
    %   3. adds what remains misaligned to the bad periods (NaNs)
    % For each frame of the movie, the output operation contains
    % 'final_win_size' (NaN if the final warp is not computed from data) and
    % 'frame_status' ('registered', 'interpolated', 'discarded', 'badperiod').
    properties
        data_processed
        operation
    end

    methods (Static)
        function warp = registerSnippet(stack, reference_img)
            % optic flow warps of a stack of frames to reference_img

            tmpdir = tempname;
            mkdir(tmpdir);
            cleaner = onCleanup(@() rmdir(tmpdir,'s'));

            p = OpticFlowRegistration(Movie(stack), reference_img);
            p.init.original_path = tmpdir;
            p = p.run;
            warp = p.operation.warp;
            clear p % before the temporary folder is deleted
        end

        function [hf, frcorrnew, frcorrold] = auditSingleCorrection(thisfail, interp_tp, movie_corrected, movie_oldreg, pl)
            % interp_tp = all_interp_tp{i_fail};
            % thisfail = thisfails(i_fail,:);

            hf = [];

            buffer = 20;

            frcorrnew = avg_frame_correlation(movie_corrected.stack( ...
                buffer:end-buffer,buffer:end-buffer, :));
            frcorrold = avg_frame_correlation(movie_oldreg.stack( ...
                buffer:end-buffer,buffer:end-buffer, :));
            frcorrnew = nanzscore(frcorrnew);
            frcorrold = nanzscore(frcorrold);

            if ~pl; return; end

            hf = figure;
            nrows = 3;
            ncols = size(interp_tp,4)+1; % nmissing + adjacent frames + extra line plot
            
            for i_fr = 1:ncols-1
                % get the actual frame numbers (but without
                % counting the bad periods!) - so these are NOT
                % necessarily the correct frame numbers in context
                actualfrnum = thisfail(1)+i_fr-2;

                % real part
                subplot(nrows,ncols,i_fr)
                imagesc(interp_tp(:,:,1,i_fr)); axis square; xticklabels([]); yticklabels([]);
                title(['fr #',num2str(actualfrnum)])
                if i_fr == 1; ylabel('real'); end

                % imaginary part
                subplot(nrows,ncols,i_fr + ncols)
                imagesc(interp_tp(:,:,2,i_fr)); axis square; xticklabels([]); yticklabels([]);
                if i_fr == 1; ylabel('imaginary'); end

                % corrected frame
                subplot(nrows,ncols,i_fr + ncols*2)
                imagesc(movie_corrected.stack(:,:,actualfrnum)); colormap('gray');
                axis square; xticklabels([]); yticklabels([]);
                if i_fr == 1; ylabel('adj. frames'); end
            end

            % restult correlation comparison
            subplot(1,ncols,ncols)
            overhang = 3; % including adjacent frames, one-sided
            idx1 = max([1,thisfail(1)-overhang]);
            idx2 = min([movie_oldreg.nfr,thisfail(2)+overhang]);
            y = [frcorrold((idx1:idx2)-1), frcorrnew((idx1:idx2)-1)];
            b = plot(y,'LineWidth',2);
            hold on
            line([1 1]*overhang+.5 , ylim , ...
                'Color','r', 'LineStyle', '--', 'LineWidth',1)
            line([1 1]*height(y)-overhang+.5 , ylim , ...
                'Color','r', 'LineStyle', '--', 'LineWidth',1)
            legend(b, {'old warp','corrected'})
            xticks(1:height(y))
            xticklabels(idx1:idx2);
            % ylim([-1 1])
            ylabel('fr/fr z-scored correlation')
            xlabel('frames')
            axis tight
        end
    end

    methods
        function obj = RegistrationCorrection(movie_in)
            arguments
                movie_in = ''
            end
            obj = obj@MovieProcessing(movie_in);

            % initialization
            obj.data_processed = obj.data_raw;
        end

        function obj = run(obj)
            % init
            fail_idx = obj.operation.fail_idx; % column vector
            transforminit = obj.operation.transforminit; % char array
            th = obj.operation.zscorethresh;
            movie = obj.data_raw; % Movie
            preregistered_movie = obj.operation.preregmovie;
            obj.data_processed = obj.data_raw;

            % load transformation maps;
            transform = robust_io('load',transforminit).process.operation;

            % bad periods of the input
            if isempty(movie.badperiods)
                bps = false(movie.nfr,1);
            else
                bps = convertPeriods(movie.badperiods(:,2:3),1,movie.nfr);
            end

            % per-frame log
            first_win_size = NaN; % unknown: registered before it was stored
            if isfield(transform,'win_size'); first_win_size = transform.win_size; end
            win_size = nan(movie.nfr,1);
            win_size(~bps) = first_win_size;
            status = repmat("registered",movie.nfr,1);
            status(bps) = "badperiod";
            obj.operation.final_win_size = win_size;
            obj.operation.frame_status = status;

            if sum(fail_idx)==0 % 
                disp('It looks like there are no fails for this trial: YAY!');
                movie_oldreg = robust_io('load',preregistered_movie, 'movie').movie;
                obj.data_processed = movie_oldreg;
                return
            end

            % retry failed frames with larger averaging windows
            frame_ids = find(~bps);
            fails = fail_idx(~bps);
            if ~isempty(obj.operation.retry_win_sizes)
                movie_oldreg = robust_io('load',preregistered_movie, 'movie').movie;
                source = robust_io('load',obj.operation.warpsource, 'movie').movie.stack;
                ref = obj.operation.warpsource_ref;
                [transform.warp, win_size(~bps), fails] = retry_failed_frames( ...
                    movie.stack(:,:,~bps), movie_oldreg.stack(:,:,~bps), ...
                    transform.warp, fails, win_size(~bps), ...
                    obj.operation.retry_win_sizes, th, frame_ids, ...
                    @(idx) source(:,:,frame_ids(idx)), ...
                    @(stack) RegistrationCorrection.registerSnippet(stack, ref));
                clear movie_oldreg source
            end

            % interpolate the warps of the frames that still fail
            thisfails = convertPeriods(fails); % [start, end] without the bad periods
            win_size(frame_ids(fails)) = NaN;
            status(frame_ids(fails)) = "interpolated";
            numfails = height(thisfails);
            
            all_interp_tp = cell(numfails,1);
            for i_fail = 1:numfails
                % extract transforms adjacent to the failed period
                idx1 = thisfails(i_fail,1)-1;
                idx2 = thisfails(i_fail,2)+1;
                if idx1<1; idx1 = idx2; end
                if idx2>size(transform.warp,4); idx2 = idx1; end
                adj_tf = transform.warp(:,:,:,[idx1,idx2]);
                nmissing = diff(thisfails(i_fail,:))+1;
                interp_tp = zeros(movie.h,movie.w,2,nmissing+2);
                
                for i_dim = 1:2
                    cube = squeeze(adj_tf(:,:,i_dim,:));
                    [ny,nx,nz]=size(cube);
                    [x, y, z] = meshgrid(1:nx, 1:ny, 1:nz);
                    [xq, yq, zq] = meshgrid(1:nx, 1:ny, 1:1/(nmissing+1):nz);
                    interp_tp(:,:,i_dim,:) = interp3(x, y, z, cube, xq, yq, zq, 'spline');
                end

                transform.warp(:,:,:,thisfails(i_fail,1):thisfails(i_fail,2)) = interp_tp(:,:,:,2:end-1);

                all_interp_tp{i_fail} = interp_tp;
                
            end

            % build processor
            p = OpticFlowRegistration(movie);
            p.operation = transform;
            p = p.run;
            movie_corrected = BasicMovieProcessor('remove_badperiods',p.data_processed).run.data_processed;
            
            % Load the previously registred movie data
            % movie_oldreg = robust_io('load',preregistered_movie, 'movie').movie;
            % movie_oldreg = BasicMovieProcessor('remove_badperiods',movie_oldreg).run.data_processed;

            % mark correction as good or bad
            buffer = 20; % spatial buffer (avoid contamination from registration borders)
            frcorrnew = avg_frame_correlation(movie_corrected.stack( ...
            buffer:end-buffer,buffer:end-buffer, :)); 
            frcorrnew = [0; nanzscore(frcorrnew)]; % nfr preserved this way
            % put into full lenght double array with nans where orig badperiods
            tmp = nan(movie.nfr,1); tmp(~bps) = frcorrnew; % this is a bit brittle. we expect sum(~bp) = length(frcorrnew), but this is not necessarily true if
            frcorrnew = tmp; clear tmp
            idx_bad = frcorrnew<th;
            bps(idx_bad) = true;
            win_size(idx_bad) = NaN;
            status(idx_bad) = "discarded";
            obj.operation.final_win_size = win_size;
            obj.operation.frame_status = status;
            bps = convertPeriods(bps);

            firstcol = [];
            if ~isempty(movie.badperiods); firstcol = movie.badperiods(1); end
            if isempty(firstcol); try; firstcol = movie.path.trial_num; catch; end; end
            if isempty(firstcol); firstcol = 1; end
            bps = [firstcol*ones(height(bps),1) , bps];
            
            movie_corrected = p.data_processed;
            movie_corrected.badperiods = bps;

            obj.data_processed = BasicMovieProcessor('replace_badperiods_with_nans',movie_corrected).run.data_processed;

            
        end
    end

end