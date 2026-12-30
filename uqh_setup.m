function root=uqh_setup()
% Add the required repository directories without relying on current folder.
root=fileparts(mfilename('fullpath'));
folders={'proposed','baselines','utilities'};
for k=1:numel(folders)
    pathk=fullfile(root,folders{k});
    assert(isfolder(pathk),'Missing repository directory: %s',pathk);
    addpath(pathk,'-begin');
end
end
