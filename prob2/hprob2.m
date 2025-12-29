function [y, J, H] = hprob2(x)

    if nargout == 1
        y = 1; %number of constraints
        return
    end

    y = x(1) - x(2)^2 - 1/2;
    J = [1, -2*x(2)];
    H = {
        [
        0 0;
        0 -2
        ]};

    return
end