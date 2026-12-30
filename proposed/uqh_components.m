function Q = uqh_components(gamma)
% Convert an n-by-4 real array or a quaternion vector to primitive doubles.
% All hot loops use this representation, not overloaded quaternion objects.
if isa(gamma,'double') || isa(gamma,'single') || isinteger(gamma)
    if isempty(gamma), Q=zeros(0,4); return; end
    if ~isreal(gamma) || ~ismatrix(gamma) || size(gamma,2)~=4
        error('UQH:Input','Numeric gamma must be an n-by-4 real array.');
    end
    Q=double(gamma);
else
    if ~isempty(gamma) && ~isvector(gamma)
        error('UQH:Input','Quaternion gamma must be a vector.');
    end
    if isempty(gamma), Q=zeros(0,4); return; end
    % MATLAB quaternion class and QTFM, respectively.
    try
        [a,b,c,d]=parts(gamma);
        Q=double([a(:),b(:),c(:),d(:)]);
    catch
        try
            a=part(gamma,1); b=part(gamma,2);
            c=part(gamma,3); d=part(gamma,4);
            Q=double([a(:),b(:),c(:),d(:)]);
        catch
            error('UQH:Input','Cannot extract quaternion components. Use n-by-4 real gamma.');
        end
    end
end
if ~isreal(Q) || any(~isfinite(Q(:)))
    error('UQH:Input','Schur components must be real and finite.');
end
end
