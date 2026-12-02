function outbit = askBoolean(prompt)

% console output is being captured (quiet preprocessing): a typed prompt
% would be invisible, so ask with a dialog instead
if pplog('iscapturing')
    msg = strrep(prompt, '\n', newline);
    if usejava('desktop')
        a = questdlg(msg, 'Preprocessing', 'Yes', 'No', 'No');
        outbit = strcmp(a, 'Yes');
        return
    end
    error('askBoolean:quiet', ['Interactive prompt during quiet preprocessing ' ...
        '(no desktop for a dialog): %s'], msg);
end

while true
    prompt = strrep(prompt,'\','\\');
    x = input(prompt, 's');
    if strcmp(x,'y') || strcmp(x,'Y') || strcmp(x,'1') || strcmp(x,'yes')
        outbit = true; break
    elseif strcmp(x,'n') || strcmp(x,'N') || strcmp(x,'0') || strcmp(x,'no')
        outbit = false; break
    else
        disp('Input invalid!')
    end
end