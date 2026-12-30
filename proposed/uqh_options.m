function opt = uqh_options(opts)
% Common options. No silently accepted misspelled fields.
if nargin<1 || isempty(opts), opts=struct(); end
if ~isstruct(opts) || ~isscalar(opts)
    error('UQH:Options','Options must be a scalar struct.');
end
opt=struct('Sigma',[],'Driver','shared','BatchSize',256, ...
    'ReunitarizeMPB',true,'ParameterTolerance',[], ...
    'ProjectOversized',false,'QueryAngles',[]);
names=fieldnames(opts);
for j=1:numel(names)
    f=names{j};
    if ~isfield(opt,f), error('UQH:Options','Unknown option: %s.',f); end
    opt.(f)=opts.(f);
end
opt.Driver=validatestring(opt.Driver,{'shared','independent'});
validateattributes(opt.BatchSize,{'numeric'},{'scalar','real','finite','integer','positive'});
if ~isempty(opt.ParameterTolerance)
    validateattributes(opt.ParameterTolerance,{'numeric'}, ...
        {'scalar','real','finite','positive','<',1});
end
if ~isscalar(opt.ReunitarizeMPB) || ~ismember(opt.ReunitarizeMPB,[0,1])
    error('UQH:Options','ReunitarizeMPB must be true or false.');
end
if ~isscalar(opt.ProjectOversized) || ~ismember(opt.ProjectOversized,[0,1])
    error('UQH:Options','ProjectOversized must be true or false.');
end
end
