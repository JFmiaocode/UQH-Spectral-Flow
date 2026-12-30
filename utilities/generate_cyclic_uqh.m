function [gamma,sigma,lambda,theta]=generate_cyclic_uqh(n,delta)
% Analytic cyclic example (equation 7.* in the manuscript).
% gamma in positive convention, last core = cos(delta)+i*sin(delta).
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(delta,{'numeric'},{'scalar','real','finite','>=',0,'<=',pi});
gamma=zeros(n,4); sigma=[ones(n-1,1);0];
gamma(n,:)=[cos(delta),sin(delta),0,0];
if delta==0, gamma(n,:)=[1,0,0,0]; end
if delta==pi, gamma(n,:)=[-1,0,0,0]; end
ell=(0:n-1).';
p=abs([(2*pi*ell+delta)/n;(2*pi*ell-delta)/n]);
p=sort(min(p,2*pi-p));
theta=mean(reshape(p,2,[]),1).';
lambda=exp(1i*theta);
lambda(theta==0)=1; lambda(theta==pi)=-1;
end
