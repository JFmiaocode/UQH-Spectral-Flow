function [gamma,sigma,lambda,Hc,info]=generate_prescribed_uqh(theta,seed)
% Type I: prescribed standard right eigenvalues exp(1i*theta).
% NEW generator: fully reorthogonalized quaternion Arnoldi on the diagonal
% unitary operator. No dense random unitary / dense Householder products.
% gamma is n-by-4 REAL data in the POSITIVE manuscript convention.
% sigma is n-by-1 REAL, with terminal zero. Hc (optional) is chi(H).
% In exact arithmetic, Arnoldi gives an orthonormal quaternion basis S
% with D*S=S*H, positive real subdiagonal ||residual||.
% Dense basis: O(n^3) work, O(n^2) storage, for accuracy experiments.
if nargin<2 || isempty(seed), seed=1; end
validateattributes(theta,{'numeric'},{'vector','real','finite','>=',0,'<=',pi,'nonempty'});
theta=sort(double(theta(:))); n=numel(theta);
lambda=exp(1i*theta);
lambda(theta==0)=1; lambda(theta==pi)=-1;
% An unreduced quaternion Hessenberg matrix cannot have standard
% nonreal multiplicity >2, or real multiplicity >1.
[freq,~,ic]=unique(theta);
mult=accumarray(ic,1);
if any(mult>2) || any(mult(freq==0 | freq==pi)>1)
    error('UQH:Multiplicity','Requested multiplicities are incompatible with an unreduced matrix.');
end
old=rng; guard=onCleanup(@()rng(old)); 
rng(seed,'twister');
D=[lambda;conj(lambda)];
U=complex(zeros(2*n,n)); R=U; % the two quaternion complex-column partners
A=complex(zeros(n)); B=A;
v=complex(randn(2*n,1),randn(2*n,1)); v=v/norm(v);
for k=1:n
    U(:,k)=v;
    R(:,k)=[-conj(v(n+1:end));conj(v(1:n))];
    w=D.*v;
    % Quaternion projection, implemented via complex BLAS. The second
    % coefficients are -conj(b) when the quaternion coefficients are a+b*j.
    % Two passes of classical Gram-Schmidt control loss of orthogonality.
    Uk=U(:,1:k); Rk=R(:,1:k);
    c=Uk'*w; d=Rk'*w;
    w=w-Uk*c-Rk*d;
    dc=Uk'*w; dd=Rk'*w;
    w=w-Uk*dc-Rk*dd;
    c=c+dc; d=d+dd;
    A(1:k,k)=c; B(1:k,k)=-conj(d);
    if k<n
        s=norm(w);
        if s<=64*n*eps
            error('UQH:ArnoldiBreakdown', ...
                'Arnoldi broke down at step %d. Try a different seed or well-separated angles.',k);
        end
        A(k+1,k)=s;
        v=w/s;
    end
end
% Extract the positive-convention core factors by active-row elimination.
% Work only with the two complex component rows; normalize each core pair.
gamma=zeros(n,4); sigma=zeros(n,1);
ra=A(1,:); rb=B(1,:);
for k=1:n-1
    a=ra(1); b=rb(1); s=real(A(k+1,k));
    rho=hypot(hypot(abs(a),abs(b)),s);
    a=a/rho; b=b/rho; s=s/rho;
    gamma(k,:)=[real(a),imag(a),real(b),imag(b)];
    sigma(k)=s;
    na=A(k+1,k+1:end); nb=B(k+1,k+1:end);
    ra=s*ra(2:end)-(a*na-b*conj(nb));
    rb=s*rb(2:end)-(a*nb+b*conj(na));
end
a=ra(1); b=rb(1); rho=hypot(abs(a),abs(b));
if rho==0 || ~isfinite(rho), error('UQH:Construction','Invalid terminal core.'); end
a=a/rho; b=b/rho;
gamma(n,:)=[real(a),imag(a),real(b),imag(b)];
if nargout>=4
    Hc=uqh_build_complex(gamma,sigma,'positive');
end
if nargout>=5
    expected=[A,B;-conj(B),conj(A)];
    S=[U,R];
    % Independent construction diagnostics; no eig used to set true values.
    info=struct('arnoldi_orthogonality',norm(S'*S-eye(2*n),'fro'),...
        'arnoldi_residual',norm(D.*S-S*expected,'fro'),...
        'reconstruction_residual',norm(Hc-expected,'fro'),...
        'unitary_residual',norm(Hc'*Hc-eye(2*n),'fro'),...
        'min_subdiagonal',min([Inf;sigma(1:n-1)]));
end
end
