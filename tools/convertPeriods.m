function [periods, len] = convertPeriods(X,reverse, len)
    arguments
        X % logical array or period matrix
        reverse logical = false;
        len double = 0
    end
    
    if ~reverse % X is logical
        X = logical(X);
        len = length(X);

        % no transitions to detect if everything is one single period
        if len > 0 && all(X); periods = [1, len]; return; end
    
        % pad with false so that periods touching either end (or covering
        % the whole vector) are detected
        d = diff([false; X(:); false]);
        pstart = find(d==1);
        pend = find(d==-1)-1;
        
        periods = [pstart, pend];
    else % X is a period matrix [:,[pstart, pend]]
        len = max([len, max(X,[],"all")]);
        periods = false(len,1);
        nps = size(X,1);
        for i = 1:nps
            thisperiod = X(i,:);
            periods(thisperiod(1):thisperiod(2)) = true;
        end
    end
end