function movedirTC(sourceFolder,destinationFolder)

    if ispc
        mv = 'move';
    elseif isunix
        mv = 'mv';
    else
        error('Unsupported operating system');
    end

    if exist(destinationFolder,'dir')
        warning(['Overwriting ',destinationFolder])
        destinationFolder_tmp = strcat(destinationFolder,'_tmp');
        runmove(mv, sourceFolder, destinationFolder_tmp);
        rmdir(destinationFolder,"s")
        runmove(mv, destinationFolder_tmp, destinationFolder);
    else
        runmove(mv, sourceFolder, destinationFolder);
    end
end

function runmove(mv, src, dst)
    % output is captured (shown only in verbose mode); a failed move is an
    % error, so we never go on to delete the existing destination
    [status, out] = system(sprintf('%s "%s" "%s"', mv, src, dst));
    if status ~= 0
        error('movedirTC:moveFailed', 'Could not move "%s" to "%s": %s', src, dst, strtrim(out));
    end
    if ~pplog('isquiet') && ~isempty(strtrim(out)); disp(strtrim(out)); end
end
