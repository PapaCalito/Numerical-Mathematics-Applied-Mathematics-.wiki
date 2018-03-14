function x = richardson(A, b, x0, omega, N )

%% Initialize

x0 = x0(:);   %Make x0 to a column vector

%% Initialize Richardson

C = eye(size(A,1)) - (omega)^-1*A; %Iterationsmatrix C

d = (omega)^-1*b;

%% Iteration

x = x0;

for k = 1:N

    x = C*x + d;

end

end