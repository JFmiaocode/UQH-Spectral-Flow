function [lambda,info] = MPB(gamma,tol,convention,opts)
% MPB: matrix-valued phase bisection, Algorithm 1.
% gamma: n-by-4 [real i j k] array, or quaternion vector.
% Legacy default is 'negative'. New generators use 'positive'.
% tol: maximum angular bracket width (default 1e-10).
% opts.Sigma: optional real complementary parameters (n-1 or n).
% opts.Driver: 'shared' (default) or 'independent' (Algorithm 1 box).
% opts.QueryAngles: if supplied, return COUNTS rather than eigenvalues.
% See README.md for the other options.
if nargin<2 || isempty(tol), tol=1e-10; end
if nargin<3 || isempty(convention), convention='negative'; end
if nargin<4, opts=struct(); end
[lambda,info]=uqh_solve(gamma,tol,convention,opts,'MPB');
end
