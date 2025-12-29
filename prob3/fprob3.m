function [y, g, h] = fprob3(x, alph)

    y = 1000 - x(1)^2 - 2*x(2)^2 - x(3)^2 - x(1)*x(2) - x(1)*x(3) + alph/2 * sum(x);
    g = -[2*x(1)+x(2)+x(3)-alph/2; x(1)+4*x(2)-alph/2; x(1)+2*x(3)-alph/2];
    h = -[
        2   1   1;
        1   4   0;
        1   0   2 
    ];

    return
end