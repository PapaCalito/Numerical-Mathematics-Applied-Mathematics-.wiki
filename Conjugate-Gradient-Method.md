function [x_k, err, quots] = cgmethod(A,b,x0,x_exact,maxIt,tol)

%% Initialize

% Make  x0  a column vector

x0 = x0(:);

% Calculate the first Rest

res = b - A*x0;

% Calculate rho_0

rho = res'*res;

% Set first conjugate direction as the first rest

d = res;

% Set space with an empty vector for err.

err = [];

% Set space with an empty vector for quots.

quots = [];

%% Iteration

x_k = x0;

rho_k = rho;

d_k = d;

k = 1;

while (norm(res) > tol && k <= maxIt)

    % Calculate the optimal step size

    a = A*d_k;

    alpha = rho_k/(d_k'*a);
    
    % overwrite x_previous
    x_previous = x_k;
    
    % Iteration
    x_k = x_previous + alpha*d_k;
    
    % Calculate from the k-th Iterationstep
    res = res - alpha*a;
    
    % Calculate next rho and save the previous one
    rho_previous = rho_k;
    rho_k = res'*res;
    
    % Calculate next conjugate direction and save the previous one 
    d_previous = d_k;
    d_k = res + (rho_k/rho_previous)*d_previous;
    
    % Fill err 
    err = [err ; normA(A, x_exact - x_k)]; 
    
    % Fill quots
    quots = [quots ; normA(A,x_exact - x_k)/normA(A,x_exact - x_previous)];
    
    k = k+1;


end

end