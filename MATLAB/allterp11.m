function o1 = allterp11(  x1, ...
                          x1i, ...
                          pf1)

% allterp11 linear inter/extrapolation (1 state, 1 value function)
% Inputs:
%   x*      :   Grid
%   x*i     :   Point to evaluate
%   pf*     :   Policy function (or value functions)
% Outputs:
%   o*      :   Interpolated/extrapolated value

% Grid lengths

nx1 = length(x1);

% Number of stochastic realizations
x2ipts = 1;

% Preallocate output
o1 = zeros(x2ipts,1);

s1 = x1(2) - x1(1);
x1i_min = x1i - x1(1);
loc1 = min(nx1-1,max(1,floor(x1i_min/s1) + 1));

xi = [x1i];
xi_left = [x1(loc1)];
xi_right = [x1(loc1+1)];

w_2 = (xi - xi_left)./ (xi_right - xi_left);
w_1 = 1 - w_2;
w1 = [w_1(1) w_2(1)];

% i2 = 1;

for m1 = 0:1
    o1 = o1 + w1(m1+1)*pf1(loc1+m1);
end

end