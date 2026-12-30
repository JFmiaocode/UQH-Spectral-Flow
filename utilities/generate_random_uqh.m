function [gamma,sigma,Hc]=generate_random_uqh(n,seed,rmax)
% Type II: independent random unit quaternion directions and U(0,rmax)
% interior radii. Positive paper convention. O(n) work/storage unless
% a dense complex representation (third output) is explicitly requested.
if nargin<2, seed=[]; end
if nargin<3 || isempty(rmax), rmax=0.9; end
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(rmax,{'numeric'},{'scalar','real','finite','>=',0,'<',1});
if ~isempty(seed)
    old=rng; guard=onCleanup(@()rng(old)); 
    rng(seed,'twister');
end
v=randn(n,4);
v=v./vecnorm(v,2,2);
r=[rmax*rand(n-1,1);1];
gamma=v.*r;
sigma=[sqrt((1-r(1:end-1)).*(1+r(1:end-1)));0];
if nargout>=3, Hc=uqh_build_complex(gamma,sigma,'positive'); end
end
