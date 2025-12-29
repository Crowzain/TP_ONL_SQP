function [y, J, H] = hprob4(x)

    
    n = length(x);
    
    if nargout == 1
        y = n-2; %number of constraints
        return
    end

    xi = x(1:end-2);
    xip1 = x(2:end-1);
    xip2 = x(3:end);
    
    exp_diff = exp(xi - xip1);
    xi_exp_diff = xi .* exp_diff;


    y = 3 * xip1.^3 + 2 * xip2 - 8 + cos(-2*xip2)/2 - cos(2*xip1)/2 + 4 * xip1 - xi_exp_diff;
    Jxi = -xi_exp_diff - exp_diff; %first column of the Jacobian matrix
    Jxip1 = 9 * xip1.^2 + sin(2*xip1) + 4 +xi_exp_diff; %2nd column of the Jacobian matrix
    Jxip2 = 2 + sin(-2*xip2); %3rd column of the Jacobian matrix



    J = spalloc(n-2, n, 3*(n-2));

    J = spdiags([Jxi Jxip1 Jxip2], [0, 1, 2], J);


    M = zeros(3, 3, n-2);

    M(1, 1, :) = - xi_exp_diff - 2*exp_diff;
    M(1, 2, :) = xi_exp_diff + exp_diff;
    M(2, 1, :) = M(1, 2, :);
    M(2, 2, :) = 18*xip1 + 2*cos(2*xip1)- xi_exp_diff;
    M(3, 3, :) = -2*cos(-2*xip1);
    for i = 1:n-2
        H{i} = spalloc(n, n, 5);
        H{i}(i:i+2, i:i+2) = M(:,:, i);
    end
    return
end