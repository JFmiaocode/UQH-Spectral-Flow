function lambda=uqh_complex_eig(Hc)
% Complex-Eig comparison as specified in Section 7.1.
% Fold to the upper half-plane and average pairs of COMPLEX values.
% Do not normalize eigenvalue moduli, so radial errors remain observable.
z=eig(Hc);
if mod(numel(z),2)~=0, error('UQH:Input','Complex order must be even.'); end
z=complex(real(z),abs(imag(z)));
[~,idx]=sort(angle(z));
lambda=mean(reshape(z(idx),2,[]),1).';
end
