function [lambda,info]=uqh_solve(gamma,tol,convention,opts,method)
% Common driver, to keep MPB / QPB timing and stopping rules identical.
validateattributes(tol,{'numeric'},{'scalar','real','finite','positive'});
P=uqh_prepare_count(gamma,method,convention,opts);
if isstruct(opts) && isfield(opts,'QueryAngles')
    [lambda,info]=uqh_eval_count(P,opts.QueryAngles);
    return
end
theta=zeros(P.n,1); info=P.info;
off=0;
for j=1:numel(P.blocks)
    K=P.blocks{j}; m=K.m;
    if m==1
        t=K.angle; nc=0; st=0;
    elseif strcmp(P.options.Driver,'shared')
        [t,nc,st]=shared_bisection(K,method,tol,P.options.BatchSize);
    else
        [t,nc,st]=independent_bisection(K,method,tol,P.options.BatchSize);
    end
    theta(off+(1:m))=t; off=off+m;
    info.num_counts=info.num_counts+nc;
    info.num_mobius_steps=info.num_mobius_steps+(m-1)*nc;
    info.stagnated_intervals=info.stagnated_intervals+st;
end
theta=sort(theta);
lambda=exp(1i*theta);
% Return exact endpoint values if a scalar block provides them.
lambda(theta==0)=1; lambda(theta==pi)=-1;
end

function [t,nc,st]=independent_bisection(K,method,tol,batch)
% Exactly the manuscript's independent rank driver, batched across ranks.
m=K.m; lo=zeros(m,1); hi=pi*ones(m,1); rank=(1:m).';
nc=0; st=0;
while true
    mid=lo+(hi-lo)/2;
    active=(hi-lo>tol) & mid>lo & mid<hi;
    if ~any(active), break; end
    idx=find(active);
    J=uqh_count_block(K,method,mid(idx),batch);
    nc=nc+numel(idx);
    right=J<rank(idx);
    lo(idx(right))=mid(idx(right)); hi(idx(~right))=mid(idx(~right));
end
t=lo+(hi-lo)/2; st=nnz(hi-lo>tol);
end

function [t,nc,st]=shared_bisection(K,method,tol,batch)
% Same rank bisection decisions, sharing identical intervals.
% At each depth each nonempty interval stores a consecutive rank range.
m=K.m; t=zeros(m,1); nc=0; st=0;
lo=0; hi=pi; first=1; last=m;
while ~isempty(lo)
    mid=lo+(hi-lo)/2;
    done=hi-lo<=tol | mid==lo | mid==hi;
    st=st+nnz(done & hi-lo>tol);
    if any(done)
        ix=find(done & first==last);
        t(first(ix))=mid(ix);
        for k=find(done & first<last).'
            t(first(k):last(k))=mid(k);
        end
    end
    keep=~done;
    lo=lo(keep); hi=hi(keep); mid=mid(keep);
    first=first(keep); last=last(keep);
    if isempty(lo), break; end
    J=uqh_count_block(K,method,mid,batch);
    nc=nc+numel(mid);
    if any(J<first-1 | J>last)
        error('UQH:UnreliableCount','A count is inconsistent with its previous bracket.');
    end
    L=J>=first; R=J<last;
    lo=[lo(L);mid(R)]; hi=[mid(L);hi(R)];
    first=[first(L);J(R)+1]; last=[J(L);last(R)];
end
end
