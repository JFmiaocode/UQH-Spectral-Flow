function J=uqh_qpb_count(K,theta)
% Algorithm 2: the paper's planar pair, unit quaternion, winding counter.
% Factored evaluation for sigma<=1e-2 avoids cancellation and product guards.
% Each column entry is one independent spectral count. No matrices,
% quaternions objects, eig, complex ops, or trig INSIDE the core loop.
g=K.g; s2=K.s2; m=K.m;
ct=cos(theta); st=sin(theta);
C=ones(size(theta)); E=zeros(size(theta));
u0=C; u1=E; u2=E; u3=E;
winding=E; low=false(size(E)); bad=low;
floor2=(16*eps)^2;
for k=1:m-1
    c=ct.*C-st.*E;
    s=st.*C+ct.*E;
    newlow=(s<0)|(s==0 & c<0);
    winding=winding+double(low & ~newlow);
    low=newlow; % half-circle preservation (Lemma in the manuscript)
    g0=g(k,1); g1=g(k,2); g2=g(k,3); g3=g(k,4);
    a=g0*u0+g1*u1+g2*u2+g3*u3;
    sk=s2(k);
    % Same Mobius map, evaluated in a factored form only for near-unit
    % parameters. The original fast path is UNCHANGED otherwise.
    if sk>0 && sk<=1e-4
        [C,E,u0,u1,u2,u3]=stable_step(c,s,u0,u1,u2,u3,g(k,:),sk,k);
        continue
    end
    d=2*(c-a);
    % (1+r^2)c-2a = 2(c-a)-sigma^2*c; reuse common scalar.
    h1=d-sk*c; h2=sk*s;
    w0=sk*u0-d*g0; w1=sk*u1-d*g1;
    w2=sk*u2-d*g2; w3=sk*u3-d*g3;
    % Bounded real components; direct squared norms cannot overflow.
    % Flag tiny norms before accepting the final count.
    hh=h1.*h1+h2.*h2;
    ww=w0.*w0+w1.*w1+w2.*w2+w3.*w3;
    bad=bad | ~(hh>floor2 & ww>floor2);
    ih=1./sqrt(hh); iw=1./sqrt(ww);
    C=h1.*ih; E=h2.*ih;
    u0=w0.*iw; u1=w1.*iw; u2=w2.*iw; u3=w3.*iw;
end
% Final rotation (no Mobius map).
c=ct.*C-st.*E; s=st.*C+ct.*E;
newlow=(s<0)|(s==0 & c<0);
winding=winding+double(low & ~newlow);
g0=g(m,1); g1=g(m,2); g2=g(m,3); g3=g(m,4);
a=g0*u0+g1*u1+g2*u2+g3*u3;
% Imag(conj(gamma_m)*u), expanded Hamilton product.
v1=g0*u1-g1*u0-g2*u3+g3*u2;
v2=g0*u2-g2*u0-g3*u1+g1*u3;
v3=g0*u3-g3*u0-g1*u2+g2*u1;
b=sqrt(v1.*v1+v2.*v2+v3.*v3);
y=abs(s);
% Compare angles in [0,pi] including ties on the correct side.
% In upper half: alpha >= delta. In lower half: delta >= 2*pi-alpha.
different=(c<0)~=(a<0);
crossprod=y.*a-c.*b;
geUpper=((c<0)&(a>=0)) | (~different & crossprod>=0);
geLower=((a<0)&(c>=0)) | (~different & crossprod<=0);
J=2*winding+double(newlow)+double((~newlow & geUpper)|(newlow & geLower));
if any(bad | ~isfinite(a) | ~isfinite(b) | ~isfinite(c) | ~isfinite(s) | J<0 | J>m)
    error('UQH:UnreliableCount','QPB encountered a nearly singular normalization or invalid count.');
end
end


function [C,E,u0,u1,u2,u3]=stable_step(c,s,u0,u1,u2,u3,g,sk,k)
% Mathematical identity (all operations are real):
%   gamma = r*g_unit; v=conj(g_unit)*u;
%   v=a+v_im, b=|v_im|, xi=c+i*s, eta=a+i*b.
%   f_plus  = 1-r*xi*eta;
%   f_minus = 1-r*xi*conj(eta);
%   e^{i psi_new} = xi*conj(f_plus*f_minus)/(|f_plus|*|f_minus|).
%   u_new = g_unit*q, where
%   Re q = Re(eta*conj(f_plus)*f_minus)/(|f_plus|*|f_minus|),
%   Im q = sk*v_im/(|f_plus|*|f_minus|).
% These are EXACTLY the original h and w, divided by their common
% modulus. We evaluate the factors separately, not the tiny product.
% rho=1-r is computed without subtracting two nearly equal numbers.
r=sqrt(1-sk);
rho=sk/(1+r);
g=g/norm(g);                  % unit direction of the same core
g0=g(1); g1=g(2); g2=g(3); g3=g(4);

% Suppress small normalization drift, without changing exact arithmetic.
R=hypot(c,s); c=c./R; s=s./R;
a=g0*u0+g1*u1+g2*u2+g3*u3;
% Subtract a signed parallel quaternion before the imaginary Hamilton
% product. Its imaginary contribution is exactly zero, which avoids
% cancellation of O(1) terms when u is almost parallel to g.
sg=ones(size(a)); sg(a<0)=-1;
x0=u0-sg*g0; x1=u1-sg*g1; x2=u2-sg*g2; x3=u3-sg*g3;
v1=g0*x1-g1*x0-g2*x3+g3*x2;
v2=g0*x2-g2*x0-g3*x1+g1*x3;
v3=g0*x3-g3*x0-g1*x2+g2*x1;
b=sqrt(v1.*v1+v2.*v2+v3.*v3);
R=hypot(a,b); a=a./R; b=b./R;
v1=v1./R; v2=v2./R; v3=v3./R;

% If c and a are close to the same real endpoint, reconstruct c-a
% using (c-a)(c+a)=b^2-s^2 and a difference of two small magnitudes.
dc=c-a;
sa=c+a;
ix=abs(sa)>1.5 & abs(dc)<0.125;
ss=abs(s(ix)); bb=b(ix);
dc(ix)=((bb-ss).*(bb+ss))./sa(ix);

% For unit planar pairs, Re(1-r*z)=(1-r)+r*|1-z|^2/2.
% Use sums of nonnegative terms instead of 1-r*cos(phi).
dp=s+b; dm=s-b;
fp=rho+(r/2)*(dc.*dc+dp.*dp);
fm=rho+(r/2)*(dc.*dc+dm.*dm);
ip=-r*(a.*dp+b.*dc);
im=-r*(a.*dm-b.*dc);
np=hypot(fp,ip);
nm=hypot(fm,im);

% Reliability check now acts on EACH factor, since no operation
% divides by the raw product np*nm. Not a lowered product cutoff.
if any(~isfinite(np)|~isfinite(nm)|np<=16*eps|nm<=16*eps)
    error('UQH:UnreliableCount',...
        'QPB factored Mobius normalization unreliable at step %d.',k);
end
x=fp./np; y=ip./np; X=fm./nm; Y=im./nm;

% The phase real component uses normalized scalar factors.
% The sine uses its known algebraic numerator, preserving the sign of s.
C=c.*(x.*X-y.*Y)+s.*(x.*Y+y.*X);
ratio=sk./np;
E=ratio.*(s./nm);
% Quaternion in the relative frame: retain the exact real/imag formula.
q0=a.*(x.*X+y.*Y)-b.*(x.*Y-y.*X);
q1=ratio.*(v1./nm); q2=ratio.*(v2./nm); q3=ratio.*(v3./nm);

% Independent norm consistency checks; all quantities now have order-one
% norms, so a small raw denominator is no longer mistaken for zero.
pn=hypot(C,E);
qn=sqrt(q0.*q0+q1.*q1+q2.*q2+q3.*q3);
if any(~isfinite(pn)|~isfinite(qn)|abs(pn-1)>1e-6|abs(qn-1)>1e-6)
    error('UQH:UnreliableCount',...
        'QPB factored phase/quaternion norm inconsistency at step %d.',k);
end
C=C./pn; E=E./pn;
q0=q0./qn; q1=q1./qn; q2=q2./qn; q3=q3./qn;

% Return from the relative frame by the SAME left Hamilton product.
u0=g0*q0-g1*q1-g2*q2-g3*q3;
u1=g0*q1+g1*q0+g2*q3-g3*q2;
u2=g0*q2-g1*q3+g2*q0+g3*q1;
u3=g0*q3+g1*q2-g2*q1+g3*q0;
un=sqrt(u0.*u0+u1.*u1+u2.*u2+u3.*u3);
u0=u0./un; u1=u1./un; u2=u2./un; u3=u3./un;
end
