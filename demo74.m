function [T,details,diagnostics]=demo74(sizes)
% DEMO74 Single-run demonstration of Section 7.4.
%   demo74                       n=512 (one solve per method)
%   demo74(32)                   small smoke test
%   demo74('quick')              same as demo74(32)
%   demo74([512 1024])           one solve per method and size
%   demo74('full')               all four paper sizes, one solve each
%
% Numerical settings follow Section 7.4. This demo runs in a single MATLAB
% session; it performs no extra warm-up solves or repeated timing trials.
% The resulting times are illustrative, rather than the paper's timings.
% Timing includes representation assembly, solver preprocessing and output
% ordering, but excludes test generation and saving results.
%
% Outputs:
% T           times and speedups (seconds)
% details     per-method solver outputs and status
% diagnostics status, spectral count and agreement with Complex-Eig
%
% Q-QR at large n can still take a long time, even for one solve.

if nargin<1 || isempty(sizes), sizes=512; end
if ischar(sizes) || (isstring(sizes) && isscalar(sizes))
    mode=validatestring(sizes,{'quick','full'});
    if strcmp(mode,'quick'), sizes=32;
    else, sizes=[512,1024,2048,4096]; end
end
validateattributes(sizes,{'numeric'},{'vector','integer','positive','finite','nonempty'});
sizes=unique(double(sizes(:)),'stable');
uqh_setup;

methods={'Complex-Eig','Q-QR','MPB','QPB'};
tol=1e-15; rmax=0.9; baseSeed=20261224;
bisectOpts=struct('Driver','shared','BatchSize',256,'ReunitarizeMPB',true);
qrOpts=struct('Tol',10*eps,'ExceptionalShifts',true,'ExceptionalPeriod',12,...
    'MaxSweepsPerBlock',200,'Verbose',false);

ns=numel(sizes); nm=numel(methods);
times=nan(ns,nm); details=cell(ns,nm);
for i=1:ns
    n=sizes(i);
    % First-trial seed from the original Section 7.4 benchmark.
    seed=baseSeed+100*round(log2(n))+1;
    [g,s]=generate_random_uqh(n,seed,rmax);
    fprintf('\nComplete-spectrum computation: n=%d, seed=%d\n',n,seed);
    % Exactly one invocation of each solver on the same Schur list.
    for m=1:nm
        job=struct('n',n,'seed',seed,'method',methods{m},...
            'tol',tol,'rmax',rmax,'bisectOpts',bisectOpts,'qrOpts',qrOpts);
        rec=struct('method',methods{m},'n',n,'seed',seed,'seconds',NaN,...
            'lambda',[],'info',struct(),'status',"not run");
        try
            timer=tic;
            [z,info]=demo74_solve(g,s,job);
            elapsed=toc(timer);
            rec.info=info;
            if isfield(info,'converged') && ~info.converged
                rec.status="not converged";
            elseif numel(z)~=n || any(~isfinite(z))
                rec.status="invalid spectrum";
            else
                rec.seconds=elapsed; rec.lambda=z(:); rec.status="OK";
                if isfield(info,'stagnated_intervals') && info.stagnated_intervals>0
                    rec.status="midpoint stagnation";
                end
            end
        catch ME
            rec.status="ERROR: "+string(ME.identifier)+" "+string(ME.message);
        end
        times(i,m)=rec.seconds;
        details{i,m}=rec;
        fprintf('  %-12s %12.6g s  %s\n',rec.method,rec.seconds,rec.status);
    end
end

% NaN marks any unavailable timing; never invent a speedup for such a solve.
denom=times(:,4); denom(~isfinite(denom) | denom<=0)=NaN;
T=array2table([sizes,times,times(:,1)./denom,...
    times(:,2)./denom,times(:,3)./denom],...
    'VariableNames',{'n','Complex_Eig','Q_QR','MPB','QPB','S_C','S_Q','S_M'});

% Diagnostic comparisons with Complex-Eig on this same input. These are
% differences against a numerical reference, not certified errors.
nr=ns*nm; ncol=zeros(nr,1); seedcol=ncol; methodcol=strings(nr,1);
status=strings(nr,1); seconds=nan(nr,1); discrepancy=seconds;
angleDiscrepancy=seconds; counts=seconds; stagnated=seconds;
row=0;
for i=1:ns
    ref=details{i,1};
    for m=1:nm
        row=row+1; a=details{i,m};
        ncol(row)=a.n; seedcol(row)=a.seed; methodcol(row)=a.method;
        status(row)=a.status; seconds(row)=a.seconds;
        if isfield(a.info,'num_counts'), counts(row)=a.info.num_counts; end
        if isfield(a.info,'stagnated_intervals'), stagnated(row)=a.info.stagnated_intervals; end
        if ~isempty(ref.lambda) && ~isempty(a.lambda)
            discrepancy(row)=max(abs(a.lambda-ref.lambda));
            angleDiscrepancy(row)=max(abs(angle(a.lambda)-angle(ref.lambda)));
        end
    end
end
diagnostics=table(ncol,seedcol,methodcol,seconds,status,discrepancy,...
    angleDiscrepancy,counts,stagnated,'VariableNames',...
    {'n','Seed','Method','Seconds','Status','DiscrepancyVsComplexEig',...
    'AngularDiscrepancyVsComplexEig','NumCounts','StagnatedIntervals'});

disp(T);
disp(diagnostics);
outdir=fullfile(pwd,'Section_7_4_single_run');
if ~isfolder(outdir), mkdir(outdir); end
writetable(T,fullfile(outdir,'Single_run_times.csv'));
writetable(diagnostics,fullfile(outdir,'Single_run_diagnostics.csv'));
save(fullfile(outdir,'Single_run_results.mat'),'T','details','diagnostics');
fprintf('Illustrative single-run results saved to %s\n',outdir);
end
