function [y, J, H] = hprob1(x)

    if nargout == 1
        y = 1; %number of constraints
        return
    end

    y = x(1)^2 + (x(2)-1)^2 - 1;
    J = [2*x(1), 2*(x(2)-1)];
    H = {2*eye(2)};

    return
end