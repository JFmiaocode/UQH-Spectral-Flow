function [J,info] = uqh_eval_count(P,theta)
% Evaluate the standard spectral count at arbitrary INTERIOR angles.
% Input shape is preserved. Exact real endpoints are handled by bisection
% as bracket boundaries, not by querying this kernel at 0 or pi.
validateattributes(theta,{'numeric'},{'real','finite','>',0,'<',pi});
sz=size(theta); q=double(theta(:));
J=zeros(size(q));
info=P.info;
for j=1:numel(P.blocks)
    K=P.blocks{j};
    J=J+uqh_count_block(K,P.method,q,P.options.BatchSize);
    if K.m>1
        info.num_counts=info.num_counts+numel(q);
        info.num_mobius_steps=info.num_mobius_steps+(K.m-1)*numel(q);
    end
end
J=reshape(J,sz);
end
