function [y, J, H] = hprob3(x)

    if nargout == 1
        y = 2; %number of constraints
        return
    end

    y1 = 8*x(1) + 14*x(2) + 7*x(3) - 56;
    y2 = sum(x.^2)-25;

    y = [y1; y2];
    J = [8 14 7; 2*x'];
    H = { zeros(3,3); 2*eye(3,3) };
    return
end