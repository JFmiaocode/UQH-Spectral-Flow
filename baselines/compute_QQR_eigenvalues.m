function [lambda,info] = compute_QQR_eigenvalues(H,opt)
% COMPUTE_QQR_EIGENVALUES  Real structure-preserving quaternion Francis QR.
%
% Independent eigenvalues-only implementation of Jia, Wei, Zhao & Chen,
% J. Comput. Appl. Math. 343 (2018), 26-48, doi:10.1016/j.cam.2018.04.019.
% Algorithms 4.3, 4.7, 4.8, 4.9; H3 transformation in Sec. 4.1.1.
%
% H is n-by-n-by-4 real data: H(:,:,1)+H(:,:,2)*i+H(:,:,3)*j+H(:,:,4)*k.
% This is the four-component representation; the paper lists components
% in the order 0,2,1,3. No full real or complex counterpart is assembled.
% Already upper JRS-Hessenberg input skips the preliminary reduction.
%
% opt.Tol                 : paper's deflation tolerance (default 10*eps)
% opt.ExceptionalShifts   : false by default (published shift rule only)
% opt.ExceptionalPeriod   : sweeps without a split before an exceptional
%                           shift, if enabled (default 12)
% opt.MaxSweepsPerBlock   : iteration limit (default 200)
% opt.Verbose             : report progress (default false)
%
% The optional exceptional shift is an explicitly disclosed extension,
% NOT part of the paper. In particular the exact cyclic permutation can
% stagnate with the published zero double shift. No full eig fallback.
% info.converged=false and NaN entries identify unresolved eigenvalues.
% The norm of each eigenvalue is NOT projected to one.
%
% Only the 8-by-8 real counterparts of 2-by-2 quaternion blocks go to eig:
% (i) Sec. 3.4.2's shift selection and (ii) final 2-by-2 blocks.
% We do not accumulate Schur vectors or update inter-block upper couplings,
% because these cannot change the eigenvalues of split diagonal blocks.

if nargin<2 || isempty(opt), opt=struct(); end
opt=options(opt);
validateattributes(H,{'numeric'},{'real','finite','nonempty'});
n=size(H,1);
if size(H,2)~=n || size(H,3)~=4 || ndims(H)~=3
    error('QQR:Input','H must be an n-by-n-by-4 real array.');
end
H=double(H);
lambda=complex(nan(n,1),nan(n,1));
info=struct('converged',false,'sweeps',0,'exceptional_shifts',0,...
    'exceptional_events',zeros(0,3),'deflated_1x1',0,'deflated_2x2',0,...
    'max_discarded_subdiagonal',0,'hessenberg_reduction',false,...
    'unresolved_indices',[],'options',opt);

%% Algorithm 4.9, step 1: Algorithm 4.3, only if needed.
% H3 = P*G in the paper, G=diag(conj(x_j)/|x_j|), P real Householder.
% W=H3^*=D*P, D=G^*. Therefore W^* H W = P D^* H D P.
already=~any(tril(H(:,:,1),-2),'all');
for j=2:4
    already=already && ~any(tril(H(:,:,j),-1),'all');
end
if ~already
    info.hessenberg_reduction=true;
    for k=1:n-1
        K=k+1:n;
        F=reshape(H(K,k,:),numel(K),4);
        [D,v,rho]=house_H3(F);
        H(K,k:n,:)=left_H3(H(K,k:n,:),D,v);
        H(:,K,:)=right_H3(H(:,K,:),D,v);
        H(K,k,:)=0; H(k+1,k,1)=rho;
    end
end

%% Algorithms 4.8 and 4.9, step 2: eigenvalues-only JRS-Schur iteration.
hi=n; prevlo=0; prevhi=0; localSweeps=0; nextReport=max(0,n-128);
nn=n*n;
while hi>=1
    % Algorithm 4.8 line 2, AS PRINTED: the two off-diagonal entries,
    % not the frequently used sum of the two diagonal norms.
    % Their quaternion moduli equal the norms of the 4-entry JRS rows.
    isub=(2:hi).'+((1:hi-1).'-1)*n;
    isup=(1:hi-1).'+((2:hi).'-1)*n;
    sub=H(isub);  % real subdiagonal
    supnorm=hypot(hypot(H(isup),H(isup+nn)),...
                  hypot(H(isup+2*nn),H(isup+3*nn)));
    cut=abs(sub)<opt.Tol*(abs(sub)+supnorm);
    if any(cut)
        info.max_discarded_subdiagonal=max(...
            info.max_discarded_subdiagonal,max(abs(sub(cut))));
        H(isub(cut))=0; sub(cut)=0;
    end
    % Largest terminal quasi-triangular section: extract one terminal
    % 1-by-1 or 2-by-2 block at a time.
    last=find(sub==0,1,'last');
    if isempty(last), lo=1; else, lo=last+1; end
    m=hi-lo+1;
    if m==1
        x=reshape(H(hi,hi,:),1,4);
        lambda(hi)=complex(x(1),norm(x(2:4)));
        info.deflated_1x1=info.deflated_1x1+1;
        hi=lo-1;
    elseif m==2
        lambda(lo:hi)=block_eigenvalues(H(lo:hi,lo:hi,:));
        info.deflated_2x2=info.deflated_2x2+1;
        hi=lo-1;
    else
        if lo~=prevlo || hi~=prevhi
            localSweeps=0; prevlo=lo; prevhi=hi;
        end
        if localSweeps>=opt.MaxSweepsPerBlock
            info.unresolved_indices=(1:hi).';
            warning('QQR:NoConvergence',...
                'Q-QR block [%d,%d] did not converge after %d sweeps; no eig fallback.',...
                lo,hi,localSweeps);
            return;
        end
        localSweeps=localSweeps+1;
        % Sec. 3.4.2 and Remark 4.13: bottom 2-by-2 JRS block,
        % smallest-magnitude standard eigenvalue with its conjugate;
        % if both standard eigenvalues are real, use both real shifts.
        [s,t]=choose_shifts(H(hi-1:hi,hi-1:hi,:));
        if opt.ExceptionalShifts && mod(localSweeps,opt.ExceptionalPeriod)==0
            % Standard-style stagnation-breaking EXTRA shift; not Jia et al.
            % Deterministic, based only on the current trailing entry.
            rho=abs(H(hi,hi-1,1));
            kr=H(hi,hi,1)+0.75*rho;
            ki=0.5*rho;
            s=2*kr; t=hypot(kr,ki)^2;
            info.exceptional_shifts=info.exceptional_shifts+1;
            info.exceptional_events(end+1,:)=[lo,hi,localSweeps]; 
        end

        %% Algorithm 4.7: Francis JRS-QR step on active block lo:hi.
        % Line 2, Eq. (3.11)-(3.12): first column of H^2-s*H+t*I.
        % Only its first THREE quaternion entries are computed.
        a=reshape(H(lo,lo,:),1,4);
        b=reshape(H(lo,lo+1,:),1,4);
        c=H(lo+1,lo,1);
        f1=[a(1)^2-sum(a(2:4).^2),2*a(1)*a(2:4)]+c*b-s*a;
        f1(1)=f1(1)+t;
        f2=c*(a+reshape(H(lo+1,lo+1,:),1,4));
        f2(1)=f2(1)-s*c;
        F=[f1;f2;c*H(lo+2,lo+1,1),0,0,0];

        % Lines 3-12: three-row/column JRS Householder bulge chase.
        for k=lo:hi-2
            K=k:k+2;
            [D,v,rho]=house_H3(F);
            q=max(lo,k-1); r=min(k+3,hi);
            H(K,q:hi,:)=left_H3(H(K,q:hi,:),D,v);
            H(lo:r,K,:)=right_H3(H(lo:r,K,:),D,v);
            if k>lo
                % Entries annihilated by the reflector in exact arithmetic.
                H(K,k-1,:)=0; H(k,k-1,1)=rho;
            end
            if k<hi-2
                F=reshape(H(k+1:k+3,k,:),3,4);
            end
        end

        % Lines 13-15: last two-row reflector.
        K=hi-1:hi;
        F=reshape(H(K,hi-2,:),2,4);
        [D,v,rho]=house_H3(F);
        H(K,hi-2:hi,:)=left_H3(H(K,hi-2:hi,:),D,v);
        % The printed line 15 omits upper rows. All active rows are
        % required for the stated similarity W^T H W.
        H(lo:hi,K,:)=right_H3(H(lo:hi,K,:),D,v);
        H(K,hi-2,:)=0; H(hi-1,hi-2,1)=rho;

        % Lines 16-18: last scalar JRS rotation makes subdiagonal real.
        F=reshape(H(hi,hi-1,:),1,4);
        [D,v,rho]=house_H3(F);
        H(hi,hi-1:hi,:)=left_H3(H(hi,hi-1:hi,:),D,v);
        % Likewise, complete the right action on all active rows.
        H(lo:hi,hi,:)=right_H3(H(lo:hi,hi,:),D,v);
        H(hi,hi-1,:)=0; H(hi,hi-1,1)=rho;

        info.sweeps=info.sweeps+1;
    end
    if opt.Verbose && (hi<=nextReport || hi==0)
        fprintf('  Q-QR: %d/%d eigenvalues converged; %d sweeps, %d exceptional shifts.\n',...
            n-hi,n,info.sweeps,info.exceptional_shifts);
        nextReport=max(0,hi-128);
    end
end
[~,idx]=sort(angle(lambda)); lambda=lambda(idx);
info.converged=true;
end

function opt=options(input)
opt=struct('Tol',10*eps,'ExceptionalShifts',false,'ExceptionalPeriod',12,...
    'MaxSweepsPerBlock',200,'Verbose',false);
if ~isstruct(input) || ~isscalar(input), error('QQR:Options','Expected scalar struct.'); end
fn=fieldnames(input);
for k=1:numel(fn)
    if ~isfield(opt,fn{k}), error('QQR:Options','Unknown option %s.',fn{k}); end
    opt.(fn{k})=input.(fn{k});
end
validateattributes(opt.Tol,{'numeric'},{'scalar','real','finite','>',eps/2,'<',1});
validateattributes(opt.ExceptionalPeriod,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(opt.MaxSweepsPerBlock,{'numeric'},{'scalar','integer','positive','finite'});
for f={'ExceptionalShifts','Verbose'}
    if ~isscalar(opt.(f{1})) || ~ismember(opt.(f{1}),[0,1])
        error('QQR:Options','%s must be logical scalar.',f{1});
    end
end
end

function [D,v,rho]=house_H3(F)
% Eq. (3.2), (3.7), and Sec. 4.1.1 H3.
% W = diag(D)*(I-2*v*v'), W^*F = rho*e1, rho >=0.
r=hypot(hypot(F(:,1),F(:,2)),hypot(F(:,3),F(:,4)));
D=zeros(size(F)); D(:,1)=1;
nz=r>0; D(nz,:)=F(nz,:)./r(nz);
rho=norm(r);
tail=norm(r(2:end));
if tail==0
    v=[]; % already real and aligned after diagonal phase rotations
else
    % Stable positive-target Householder. Avoid r(1)-rho cancellation:
    % (r(1)-rho)/tail = -tail/(rho+r(1)).
    v=[-(tail/rho)/(1+r(1)/rho);r(2:end)/tail];
    v=v/norm(v);
end
end

function Y=left_H3(X,D,v)
% W^* X = P D^* X. Quaternion products in real components.
a=X(:,:,1); b=X(:,:,2); c=X(:,:,3); d=X(:,:,4);
u=D(:,1); p=D(:,2); q=D(:,3); r=D(:,4);
Y=cat(3,u.*a+p.*b+q.*c+r.*d,...
        u.*b-p.*a-q.*d+r.*c,...
        u.*c+p.*d-q.*a-r.*b,...
        u.*d-p.*c+q.*b-r.*a);
if ~isempty(v)
    sz=size(Y); Y=reshape(Y,numel(v),[]);
    Y=Y-2*v*(v.'*Y); Y=reshape(Y,sz);
end
end

function Y=right_H3(X,D,v)
% X W = X D P (the ORDER of D and P is essential).
a=X(:,:,1); b=X(:,:,2); c=X(:,:,3); d=X(:,:,4);
u=D(:,1).'; p=D(:,2).'; q=D(:,3).'; r=D(:,4).';
Y=cat(3,a.*u-b.*p-c.*q-d.*r,...
        a.*p+b.*u+c.*r-d.*q,...
        a.*q-b.*r+c.*u+d.*p,...
        a.*r+b.*q-c.*p+d.*u);
if ~isempty(v)
    for j=1:4
        T=Y(:,:,j);
        Y(:,:,j)=T-2*(T*v)*v.';
    end
end
end

function [s,t]=choose_shifts(B)
% Smallest-magnitude conjugate shifts of the trailing 8-by-8 real
% counterpart. Real shifts are handled as in Sec. 3.4.2.
z=block_eigenvalues(B);
scale=max(abs(z));
if all(abs(imag(z))<=16*eps*scale)
    z=real(z); s=z(1)+z(2); t=z(1)*z(2);
else
    [~,k]=min(abs(z)); kappa=z(k);
    s=2*real(kappa); t=abs(kappa)^2;
end
end

function z=block_eigenvalues(B)
% Eq. (2.1), explicitly ONLY for this 2-by-2 quaternion diagonal block.
A=B(:,:,1); C=B(:,:,2); D=B(:,:,3); E=B(:,:,4);
R=[A,D,C,E;-D,A,E,-C;-C,-E,A,D;-E,C,-D,A];
w=eig(R); w=complex(real(w),abs(imag(w)));
% The real counterpart contributes four folded copies of each of the
% two standard eigenvalues. Cluster by distance, not simply by phase:
% this also handles two real eigenvalues and equal-angle distinct roots.
[~,p]=sort(abs(w-w(1)));
z=[mean(w(p(1:4)));mean(w(p(5:8)))];
end
