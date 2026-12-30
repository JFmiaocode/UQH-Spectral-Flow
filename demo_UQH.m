function [lambda,summary,gamma,sigma]=demo_UQH(method,n,tol,seed)
% DEMO_UQH Run MPB, QPB, or both on the same test problem.
%   demo_UQH('MPB')             MPB only
%   demo_UQH('QPB')             QPB only
%   demo_UQH('both',512,1e-10)  both solvers
%   [lambda,T,g,s] = demo_UQH('QPB',64,1e-10,1)
%
% No quaternion toolbox required; gamma is n-by-4 [real i j k].
% A prescribed spectrum is used so that accuracy can be assessed without
% a competing eigensolver. Test generation is excluded from solver timing.
% For large n and random Schur inputs, call the public functions directly
% (see README.md); the prescribed-spectrum construction is dense.

if nargin<1 || isempty(method), method='both'; end
if nargin<2 || isempty(n), n=64; end
if nargin<3 || isempty(tol), tol=1e-10; end
if nargin<4 || isempty(seed), seed=1; end
method=validatestring(method,{'MPB','QPB','both'});
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(tol,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','finite'});
uqh_setup;
old=rng; guard=onCleanup(@()rng(old)); 
rng(seed,'twister');
thetaRef=pi*((0:n-1).'+0.25+0.5*rand(n,1))/n;
[gamma,sigma,lambdaRef]=generate_prescribed_uqh(thetaRef,seed);
opts=struct('Sigma',sigma,'Driver','shared','BatchSize',256,...
    'ReunitarizeMPB',true);
if strcmp(method,'both'), methods={'MPB','QPB'};
else, methods={method}; end
m=numel(methods); lambda=struct();
seconds=nan(m,1); angularError=seconds; eigenvalueError=seconds;
counts=seconds; stagnated=seconds;
for k=1:m
    name=methods{k};
    if strcmp(name,'MPB'), solve=@MPB;
    else, solve=@QPB; end
    timer=tic;
    [z,info]=solve(gamma,tol,'positive',opts);
    seconds(k)=toc(timer);
    lambda.(name)=z;
    angularError(k)=max(abs(angle(z)-thetaRef));
    eigenvalueError(k)=max(abs(z-lambdaRef));
    counts(k)=info.num_counts; stagnated(k)=info.stagnated_intervals;
end
lambda.reference=lambdaRef;
summary=table(string(methods(:)),seconds,angularError,eigenvalueError,counts,stagnated,...
    'VariableNames',{'Method','Seconds','MaxAngularError','MaxEigenvalueError',...
    'NumCounts','StagnatedIntervals'});
fprintf('Prescribed standard right spectrum: n=%d, angular tolerance %.3g\n',n,tol);
disp(summary);
% Errors are measured against the prescribed eigenangles. The generator
% itself uses floating-point arithmetic, and exact-count theory alone is
% not a finite-precision certificate.
figure('Name','Standard right eigenvalues','Color','w');
t=linspace(0,pi,400);
plot(cos(t),sin(t),'Color',[.75 .75 .75],'HandleVisibility','off'); hold on;
plot(real(lambdaRef),imag(lambdaRef),'k.','DisplayName','Prescribed spectrum');
if isfield(lambda,'MPB')
    plot(real(lambda.MPB),imag(lambda.MPB),'bo','MarkerSize',6,'DisplayName','MPB');
end
if isfield(lambda,'QPB')
    plot(real(lambda.QPB),imag(lambda.QPB),'rx','MarkerSize',6,'DisplayName','QPB');
end
axis equal; grid on; xlabel('Real part'); ylabel('Imaginary part');
title(sprintf('Standard right spectrum (n = %d)',n));
legend('Location','best'); hold off;
end
