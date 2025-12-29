function  [f,g,H]=frosen(x)
   xi = x(1:end-1);
   xip1 = x(2:end);
   f = sum((100*(xip1-xi.^2).^2+(xi-1).^2));
   if (nargout == 1), return, end
   n = length(x);
   g = zeros(n,1);
  
   g(1:end-1) = 400*xi.*(xi.^2-xip1)-2*(1-xi);
   g(2:end) = g(2:end) + 200*(xip1-xi.^2);

   if (nargout == 2), return, end
   
    d = zeros(n,1); 
    d(1:end-1) = 1200*xi.^2-400*xip1+2;
    d(2:end) = d(2:end) + 200;

    dm1 = -400*x(1:end-1);
    H = spdiags(d, 0, n, n) +sparse(diag(dm1(1:end), 1)+ diag(dm1(1:end), -1));
end

