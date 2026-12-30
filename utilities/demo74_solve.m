function [z,info]=demo74_solve(g,s,job)
% The four existing numerical solvers are unchanged. This small wrapper
% constructs only the representation required by each method. The caller
% times this function, including preparation, conversion and ordering.
switch job.method
    case 'Complex-Eig'
        Hc=uqh_build_complex(g,s,'positive');
        z=uqh_complex_eig(Hc);
        info=struct('converged',true);
    case 'Q-QR'
        H=build_quaternion(g,s);
        [z,info]=compute_QQR_eigenvalues(H,job.qrOpts);
    case 'MPB'
        opt=job.bisectOpts; opt.Sigma=s;
        [z,info]=MPB(g,job.tol,'positive',opt);
    case 'QPB'
        opt=job.bisectOpts; opt.Sigma=s;
        [z,info]=QPB(g,job.tol,'positive',opt);
    otherwise
        error('Demo74:Method','Unknown method.');
end
z=z(:); [~,order]=sort(angle(z)); z=z(order);
end

function H=build_quaternion(g,sigma)
% Direct n-by-n-by-4 real assembly, same as Figure 7.2. No disposable
% dense 2n-by-2n complex matrix is formed for Q-QR.
[Q,sigma]=uqh_parameters(g,'positive',uqh_options(struct('Sigma',sigma)));
n=size(Q,1); H=zeros(n,n,4);
a=complex(Q(:,1),Q(:,2)); b=complex(Q(:,3),Q(:,4));
for i=1:n
    scale=[1;cumprod(sigma(i:n-1))].';
    ac=a(i:n).'; bc=b(i:n).';
    if i==1
        A=scale.*ac; B=scale.*bc;
    else
        A=scale.*(-conj(a(i-1))*ac-b(i-1)*conj(bc));
        B=scale.*(-conj(a(i-1))*bc+b(i-1)*conj(ac));
        H(i,i-1,1)=sigma(i-1);
    end
    H(i,i:n,1)=real(A); H(i,i:n,2)=imag(A);
    H(i,i:n,3)=real(B); H(i,i:n,4)=imag(B);
end
end
