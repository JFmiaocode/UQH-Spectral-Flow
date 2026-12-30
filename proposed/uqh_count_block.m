function J=uqh_count_block(K,method,theta,batchSize)
% Internal bounded-batch dispatcher. Inputs are column vectors.
if K.m==1
    J=double(theta>=K.angle);
    return
end
J=zeros(size(theta));
for k=1:batchSize:numel(theta)
    idx=k:min(k+batchSize-1,numel(theta));
    if strcmp(method,'MPB')
        J(idx)=uqh_mpb_count(K,theta(idx));
    else
        J(idx)=uqh_qpb_count(K,theta(idx));
    end
end
end
