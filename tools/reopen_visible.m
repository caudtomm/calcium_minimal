function reopen_visible(hf)
%REOPEN_VISIBLE Make hidden figures show up when their .fig is reopened
%   hf: array of figure handles. Call before savefig/saveas.
%
% A .fig file stores the 'Visible' state: saved while hidden (headless
% preprocessing), it would also reopen hidden. The CreateFcn set here only
% runs when the file is loaded, so the current figure stays hidden. Visible
% figures are left untouched.

for i = 1:numel(hf)
    if strcmp(get(hf(i),'Visible'),'off')
        set(hf(i),'CreateFcn','set(gcbo,''Visible'',''on'')');
    end
end
end
