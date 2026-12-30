function [Hc,A,B]=uqh_build_complex(gamma,sigma,convention)
% O(n^2) assembly, using the positive core product, not dense core multiplies.
% Hc=chi(H) in the standard (all first coordinates, all second coordinates)
% order. Quaternion H=A+B*j with A,B complex. No quaternion toolbox.
if nargin<2, sigma=[]; end
if nargin<3 || isempty(convention), convention='positive'; end
opt=uqh_options(struct('Sigma',sigma));
[Q,sigma]=uqh_parameters(gamma,convention,opt);
n=size(Q,1); A=complex(zeros(n)); B=A;
if n==0, Hc=complex(zeros(0)); return; end
a=complex(Q(:,1),Q(:,2)); b=complex(Q(:,3),Q(:,4));
for i=1:n
    scale=[1;cumprod(sigma(i:n-1))].';
    ac=a(i:n).'; bc=b(i:n).';
    if i==1
        A(i,i:n)=scale.*ac; B(i,i:n)=scale.*bc;
    else
        % -conj(gamma_{i-1})*gamma_j, order is essential.
        A(i,i:n)=scale.*(-conj(a(i-1))*ac-b(i-1)*conj(bc));
        B(i,i:n)=scale.*(-conj(a(i-1))*bc+b(i-1)*conj(ac));
        A(i,i-1)=sigma(i-1);
    end
end
Hc=[A,B;-conj(B),conj(A)];
end
