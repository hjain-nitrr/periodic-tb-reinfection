function run_revision(out)
% Use a fresh destination to keep earlier runs available for comparison.
if nargin==0, out=fullfile(fileparts(mfilename('fullpath')),'revised_results'); end
if exist(out,'dir') && numel(dir(out))>2, error('Choose an empty results directory.'); end
if ~exist(out,'dir'), mkdir(out); end
tb_exposure(out)
tb_bounds(out)
tb_width(out)
tb_rapid_folds(out)
verify_revisions(out)
end
