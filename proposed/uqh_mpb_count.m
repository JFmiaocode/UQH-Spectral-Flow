function J=uqh_mpb_count(K,theta)
% Algorithm 1: full complex 2-by-2 unitary Mobius recurrence.
% Batched fixed-size right solves. A general MATLAB right solve is used
% for poorly conditioned 2-by-2 systems, rather than an explicit inverse.
z=complex(cos(theta),sin(theta)); m=K.m;
w11=complex(ones(size(theta))); w12=complex(zeros(size(theta)));
w21=w12; w22=w11;
Phi=2*theta; correction=zeros(size(theta));
for k=1:m-1
    a=K.a(k); b=K.b(k); ac=conj(a); bc=conj(b);
    x11=z.*w11; x12=z.*w12; x21=z.*w21; x22=z.*w22;
    % D = I - Gamma'*X, with Gamma=[a b;-conj(b) conj(a)].
    d11=1-ac*x11+b*x21; d12=-ac*x12+b*x22;
    d21=-bc*x11-a*x21; d22=1-bc*x12-a*x22;
    dd=d11.*d22-d12.*d21;
    f2=abs(d11).^2+abs(d12).^2+abs(d21).^2+abs(d22).^2;
    if any(~isfinite(f2) | f2<=(16*eps)^2)
        error('UQH:NearSingular','MPB: small Mobius denominator at step %d.',k);
    end
    rare=abs(dd)<1e-3*f2;
    % For well-conditioned systems solve both rows using the specialized
    % two-by-two elimination formula; do not construct D^{-1}.
    y11=x11-a; y12=x12-b; y21=x21+bc; y22=x22-ac;
    safe=dd; safe(rare)=1; % overwrite exceptional entries below
    invdet=1./safe;
    w11=(y11.*d22-y12.*d21).*invdet;
    w12=(y12.*d11-y11.*d12).*invdet;
    w21=(y21.*d22-y22.*d21).*invdet;
    w22=(y22.*d11-y21.*d12).*invdet;
    if any(rare)
        for t=find(rare).'
            D=[d11(t),d12(t);d21(t),d22(t)];
            if rcond(D)<16*eps
                error('UQH:NearSingular','MPB: nearly singular denominator at step %d.',k);
            end
            Y=[y11(t),y12(t);y21(t),y22(t)]/D;
            w11(t)=Y(1,1); w12(t)=Y(1,2);
            w21(t)=Y(2,1); w22(t)=Y(2,2);
            % Scaled determinant argument (positive scaling preserves it).
            sc=max(abs(D(:)));
            dd(t)=det(D/sc);
        end
    end
    omega=angle(dd);
    increment=2*theta-2*omega-correction;
    tmp=Phi+increment; correction=(tmp-Phi)-increment; Phi=tmp;
    if K.project
        % Exact 2-by-2 unitary polar factor:
        % U=(W+phase(det W)*adj(W)^*)/sqrt(||W||_F^2+2|det W|).
        % This is an identity on exact unitary iterates and preserves
        % the determinant phase, but suppresses accumulated radial drift.
        dw=w11.*w22-w12.*w21; mag=abs(dw);
        f2=abs(w11).^2+abs(w12).^2+abs(w21).^2+abs(w22).^2;
        if any(~isfinite(f2) | ~isfinite(mag) | mag<0.5 | f2>4)
            error('UQH:UnreliableCount','MPB lost unitary structure at step %d.',k);
        end
        phase=dw./mag; t=1./sqrt(f2+2*mag);
        v11=(w11+phase.*conj(w22)).*t;
        v12=(w12-phase.*conj(w21)).*t;
        v21=(w21-phase.*conj(w12)).*t;
        v22=(w22+phase.*conj(w11)).*t;
        w11=v11; w12=v12; w21=v21; w22=v22;
    end
end
% Terminal V = -exp(i*theta)*Gamma_m'*W.
a=K.a(m); b=K.b(m); ac=conj(a); bc=conj(b);
v11=-z.*(ac*w11-b*w21); v12=-z.*(ac*w12-b*w22);
v21=-z.*(bc*w11+a*w21); v22=-z.*(bc*w12+a*w22);
% Specialized 2-by-2 eigensolve: use the centered discriminant to
% avoid the cancellation in trace(V)^2-4*det(V) at repeated phases.
t=(v11+v22)/2; d=(v11-v22)/2;
e=sqrt(d.*d+v12.*v21);
p1=angle(t+e); p2=angle(t-e);
p1(p1==pi)=-pi; p2(p2==pi)=-pi;
Jreal=(Phi-p1-p2)/(2*pi); J=round(Jreal);
if any(~isfinite(Jreal) | abs(Jreal-J)>0.125 | J<0 | J>m)
    error('UQH:UnreliableCount','MPB produced a numerically inconsistent spectral count.');
end
end
