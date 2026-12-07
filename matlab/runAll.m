%% Reproduce every thesis result and run the test suite.
%   >> cd matlab
%   >> runAll
here = fileparts(mfilename('fullpath'));
addpath(here);

run(fullfile(here, 'examples', 'reproduceBaseline.m'));
run(fullfile(here, 'examples', 'reproduceAdaptiveGating.m'));
run(fullfile(here, 'examples', 'reproduceMatchedFiltering.m'));

results = runtests(fullfile(here, 'tests'));
disp(table(results));
