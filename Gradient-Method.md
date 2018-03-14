function [x_k, err, quots] = gradientmethod(A,b,x0,x_exact,maxIt,tol)


%% Initialize

% Make  x0  a column vector

x0 = x0(:);

% Calculate the first Rest

res = b - A*x0;

% Set space with an empty vector for err.

err = [];

% Set space with an empty vector for quots.

quots = [];

%% Iteration

x_k = x0;

k = 1;

while (norm(res) > tol && k <= maxIt)

   % Calculate the optimal step size
    a = A*res;

    lambda_opt = (res'*res)/(res'*a);
    
   % overwrite x_previous
    x_previous = x_k;
    
    % Iteration
    x_k = x_previous + lambda_opt*res;
    
    % Calculate the rest from the k-th Iterationstep
    res = res - lambda_opt*a;
    
    % Fill err
    err = [err ; normA(A, x_exact - x_k)]; 
    
    % Fill quots
    quots = [quots ; normA(A,x_exact - x_k)/normA(A,x_exact - x_previous)];
    
    k = k+1;

end

end