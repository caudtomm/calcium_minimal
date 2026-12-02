function cfg = loadWorkflowConfig(section, filename)
%LOADWORKFLOWCONFIG Read data locations for the workflow scripts from a
% JSON file in the current folder (never generated automatically).
%
%   cfg = loadWorkflowConfig(section)            % reads ./workflow_config.json
%   cfg = loadWorkflowConfig(section, filename)
%
%   section : 'preprocessing', 'experiment' or 'postprocessing'
%   cfg     : that section's fields, plus 'drive' (top-level, shared) unless
%             the section sets its own.
%
% See workflow_config.example.json in the codebase root for the format.
% Backslashes in JSON strings must be escaped ("\\tachyon" -> "\\\\tachyon").

    arguments
        section char {mustBeMember(section, {'preprocessing','experiment','postprocessing'})}
        filename char = 'workflow_config.json'
    end

    f = fullfile(pwd, filename);
    if ~isfile(f)
        error('loadWorkflowConfig:notFound', ['No %s in the current folder (%s).\n' ...
            'Create it from workflow_config.example.json in the codebase root.'], filename, pwd);
    end
    try
        J = jsondecode(fileread(f));
    catch ME
        error('loadWorkflowConfig:badJson', 'Could not parse %s: %s', f, ME.message);
    end
    if ~isfield(J, section)
        error('loadWorkflowConfig:noSection', '%s has no "%s" section.', f, section);
    end
    cfg = J.(section);
    if isfield(J, 'drive') && ~isfield(cfg, 'drive')
        cfg.drive = J.drive;
    end

    % required fields per section
    switch section
        case 'preprocessing'
            req = {'drive','datafolder','subjectID','group','odordelay'};
        case 'experiment'
            req = {'drive','datafolder','data_record'};
        case 'postprocessing'
            req = {'experiment_file'};
    end
    missing = req(~isfield(cfg, req));
    if ~isempty(missing)
        error('loadWorkflowConfig:missingField', '%s: section "%s" is missing: %s', ...
            f, section, strjoin(missing, ', '));
    end
end
