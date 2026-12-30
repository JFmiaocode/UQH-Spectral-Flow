function selftest_uqh
% Run in MATLAB R2025b: selftest_uqh
% No extra toolbox required. Tests the actual MATLAB functions.
uqh_setup;
rng(20261222,'twister');
tol=1e-10; err=0; cnt=0;
for n=[1,2,5,16,32,64]
    for type=1:3
        [g,s]=generate_random_uqh(n,1000+n+type);
        if type==2 && n>2
            ix=1:3:n-1;
            g(ix,:)=g(ix,:)./vecnorm(g(ix,:),2,2); s(ix)=0;
        elseif type==3
            [g,s]=generate_cyclic_uqh(n,pi*mod(n,2));
        end
        Hc=uqh_build_complex(g,s);
        ref=uqh_complex_eig(Hc); tr=sort(abs(angle(ref)));
        t=pi*(0.001+0.998*rand(60,1));
        expected=sum(t>=tr.',2);
        opts=struct('Sigma',s);
        p1=uqh_prepare_count(g,'MPB','positive',opts);
        p2=uqh_prepare_count(g,'QPB','positive',opts);
        assert(isequal(uqh_eval_count(p1,t),expected),'MPB count mismatch.');
        assert(isequal(uqh_eval_count(p2,t),expected),'QPB count mismatch.');
        cnt=cnt+2*numel(t);
        [l1,i1]=MPB(g,tol,'positive',opts);
        [l2,i2]=QPB(g,tol,'positive',opts);
        e=max([abs(abs(angle(l1))-tr);abs(abs(angle(l2))-tr)]);
        assert(e<=tol/2+1e-12,'Eigenangle error exceeds expected bound.');
        err=max(err,e);
        if n<=16
            ind=opts; ind.Driver='independent';
            v1=MPB(g,tol,'positive',ind);
            v2=QPB(g,tol,'positive',ind);
            assert(max(abs(v1-l1))<1e-13 && max(abs(v2-l2))<1e-13,...
                'Independent/shared mismatch.');
            % Legacy negative sign convention must compute the same spectrum.
            old=QPB(-g,tol,'negative',opts);
            assert(max(abs(old-l2))<1e-13,'Sign convention mismatch.');
        end
        assert(i1.num_counts>=0 && i2.num_counts>=0);
    end
end
referr=0;
for n=[1,16,32,64,128]
    t=pi*((0:n-1).'+0.25+0.5*rand(n,1))/n;
    [g,s,lam,Hc,info]=generate_prescribed_uqh(t,n);
    referr=max(referr,max(abs(uqh_complex_eig(Hc)-lam)));
    assert(info.reconstruction_residual<1e-10 && info.unitary_residual<1e-10);
    assert(max(abs(uqh_complex_eig(Hc)-lam))<1e-11);
    if n<=32
        a=MPB(g,tol,'positive',struct('Sigma',s));
        b=QPB(g,tol,'positive',struct('Sigma',s));
        assert(max(abs(a-lam))<tol/2+1e-12 && max(abs(b-lam))<tol/2+1e-12);
    end
end
% Check count-only interface and preservation of query shape.
[g,s]=generate_cyclic_uqh(32,0);
q=pi*((1:25)-0.31)/26;
a=MPB(g,[],'positive',struct('Sigma',s,'QueryAngles',q));
b=QPB(g,[],'positive',struct('Sigma',s,'QueryAngles',q));
assert(isequal(size(a),size(q)) && isequal(a,b));
fprintf('PASS: %d reference count comparisons. Max angle error %.3e.\n',cnt,err);
fprintf('Prescribed construction max eigenvalue discrepancy %.3e.\n',referr);
end
