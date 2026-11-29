% Runs PitchDamper.m and writes its matrices to matlab/check/ so that the tests can compare
% them with the Python port. Works in MATLAB and in GNU Octave with the control package.

PitchDamper                                  % calls GetLinearizedModel, which starts with "clear"

here = fileparts(mfilename('fullpath'));
out = fullfile(here, 'check');
if ~exist(out, 'dir'), mkdir(out); end

dlmwrite(fullfile(out, 'A_long.csv'),     A_long,      'delimiter', ',', 'precision', '%.12g');
dlmwrite(fullfile(out, 'B_elevator.csv'), B_long(:,3), 'delimiter', ',', 'precision', '%.12g');
dlmwrite(fullfile(out, 'A_closed.csv'),   A_cl,        'delimiter', ',', 'precision', '%.12g');
disp('matrices written to matlab/check')
