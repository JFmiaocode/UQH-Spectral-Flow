function [Q,sigma,cuts,info] = uqh_parameters(gamma,convention,opt)
% Convert to the manuscript's positive convention and validate core pairs.
% No approximate deflation. With explicit sigma, ONLY sigma=0 is a split.
Q=uqh_components(gamma);
convention=validatestring(convention,{'positive','negative'});
if strcmp(convention,'negative'), Q=-Q; end
n=size(Q,1);
tol=opt.ParameterTolerance;
if isempty(tol), tol=max(1e-12,64*n*eps); end
info=struct('num_counts',0,'num_mobius_steps',0,'num_blocks',0,...
    'split_indices',zeros(0,1),'projected_interior',zeros(0,1),...
    'terminal_norm_correction',0,'max_core_correction',0,...
    'input_convention',convention,'driver',opt.Driver,...
    'stagnated_intervals',0);
if n==0
    sigma=zeros(0,1); cuts=0; return
end
r=vecnorm(Q,2,2);
if any(~isfinite(r)) || abs(r(n)-1)>tol
    error('UQH:InvalidParameters','Terminal Schur parameter must have norm one.');
end
info.terminal_norm_correction=abs(r(n)-1);
Q(n,:)=Q(n,:)/r(n);
if ~isempty(opt.Sigma)
    validateattributes(opt.Sigma,{'numeric'},{'vector','real','finite','nonnegative'});
    sigma=double(opt.Sigma(:));
    if numel(sigma)==n-1
        sigma=[sigma;0];
    elseif numel(sigma)~=n || sigma(n)~=0
        error('UQH:Input','Sigma must have n-1 components, or n with terminal zero.');
    end
    pairnorm=hypot(r(1:n-1),sigma(1:n-1));
    if any(abs(pairnorm-1)>tol)
        error('UQH:InvalidParameters','Inconsistent core pairs: |gamma|^2+sigma^2 must be one.');
    end
    if n>1
        info.max_core_correction=max(abs(pairnorm-1));
        Q(1:n-1,:)=Q(1:n-1,:)./pairnorm;
        sigma(1:n-1)=sigma(1:n-1)./pairnorm;
    end
else
    oversized=find(r(1:n-1)>1);
    if ~isempty(oversized)
        if any(r(oversized)>1+tol) || ~opt.ProjectOversized
            error('UQH:InvalidParameters',['Interior norm exceeds one. ' ...
                'Supply consistent Sigma, or explicitly request ProjectOversized.']);
        end
        warning('UQH:ProjectedInput','Normalizing and splitting %d oversized cores.',numel(oversized));
        info.projected_interior=oversized;
        Q(oversized,:)=Q(oversized,:)./r(oversized);
        r(oversized)=1;
    end
    % Avoid subtracting two squares near r=1.
    sigma=[sqrt((1-r(1:n-1)).*(1+r(1:n-1)));0];
end
split=find(sigma(1:n-1)==0);
if ~isempty(split)
    Q(split,:)=Q(split,:)./vecnorm(Q(split,:),2,2);
end
cuts=[0;split;n];
info.split_indices=split;
info.num_blocks=numel(cuts)-1;
end
