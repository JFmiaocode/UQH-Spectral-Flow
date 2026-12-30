function P = uqh_prepare_count(gamma,method,convention,opts)
% Prepare once for repeated counts (e.g. Section 7.3).
% P = uqh_prepare_count(gamma,'MPB','positive',struct('Sigma',sigma));
% J = uqh_eval_count(P,angles);  only 0 < angles < pi.
if nargin<3 || isempty(convention), convention='negative'; end
if nargin<4, opts=struct(); end
opt=uqh_options(opts);
method=validatestring(method,{'MPB','QPB'});
[Q,sigma,cuts,info]=uqh_parameters(gamma,convention,opt);
P=struct('method',method,'n',size(Q,1),'blocks',[],'options',opt,'info',info);
P.blocks=cell(numel(cuts)-1,1);
for j=1:numel(P.blocks)
    a=cuts(j)+1; b=cuts(j+1);
    B=Q(a:b,:); m=b-a+1;
    if a>1
        % Positive convention: all subsequent parameters are left
        % multiplied by -conj(original split parameter).
        d=Q(a-1,:).*[-1,1,1,1];
        oldr=vecnorm(B,2,2);
        x=B(:,1); y=B(:,2); z=B(:,3); t=B(:,4);
        B=[d(1)*x-d(2)*y-d(3)*z-d(4)*t,...
           d(1)*y+d(2)*x+d(3)*t-d(4)*z,...
           d(1)*z-d(2)*t+d(3)*x+d(4)*y,...
           d(1)*t+d(2)*z-d(3)*y+d(4)*x];
        nz=oldr>0;
        B(nz,:)=B(nz,:).*(oldr(nz)./vecnorm(B(nz,:),2,2));
    end
    B(end,:)=B(end,:)/norm(B(end,:));
    if m==1
        K=struct('m',1,'angle',atan2(norm(B(1,2:4)),B(1,1)));
    elseif strcmp(method,'MPB')
        K=struct('m',m,'a',complex(B(:,1),B(:,2)),...
            'b',complex(B(:,3),B(:,4)),...
            'project',logical(opt.ReunitarizeMPB));
    else
        K=struct('m',m,'g',B,'s2',sigma(a:b-1).^2);
    end
    P.blocks{j}=K;
end
% Do not retain an unnecessary copy of the original input or all query angles.
P.options.Sigma=[]; P.options.QueryAngles=[];
end
