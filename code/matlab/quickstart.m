function varargout = quickstart(capture, n_blocks)
% QUICKSTART  Read one capture and form its 16 x 16 sample covariance matrix. Plain MATLAB (R2016b or newer).
%
% In the MATLAB Command Window, with the repository folder as the current folder:
%   cd code/matlab
%   quickstart                          the sample data/single_source_004
%   quickstart('two_source_002')        another capture
%   R = quickstart('two_source_002', 100);   the first 100 blocks instead of 30, and return R
%
% The lines between the two rules below are the whole method; copy them into your own code.

if nargin < 1, capture = 'single_source_004'; end
if nargin < 2, n_blocks = 30; end                                  % the paper uses the first 30 blocks
[~, id] = fileparts(strip(capture, 'right', '/'));
file = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'data', id, 'iq.h5');
info = h5info(file, '/iq');
nb = min(n_blocks, info.Dataspace.Size(4));                       % fewer blocks if the file has fewer

% ----------------------------------------------------------------------------------------------------------------
iq = h5read(file, '/iq', [1 1 1 1], [2 32768 16 nb]);            % 2 x 32768 x 16 x nb int16 (I/Q, sample, channel, block)
x  = complex(double(iq(1,:,:,:)), double(iq(2,:,:,:)));
X  = reshape(permute(x, [3 2 4 1]), 16, []);                      % 16 x (32768 * nb): one snapshot per column
R  = (X * X') / size(X, 2);                                       % 16 x 16 sample covariance matrix
% ----------------------------------------------------------------------------------------------------------------

fprintf('%s: %d blocks, X is %d x %d, R is %d x %d\n', id, nb, size(X, 1), size(X, 2), size(R, 1), size(R, 2));
fprintf('channel                 %s\n', sprintf('%6d', 1:16));
fprintf('power (dB re 1 code^2)  %s\n', sprintf('%6.1f', 10 * log10(real(diag(R)))));
fprintf('phase vs channel 1 (deg)%s\n', sprintf('%6.0f', rad2deg(angle(R(:, 1)))));
fprintf('(uncalibrated: the phases include each channel''s own offset; see calibration.json)\n');
if nargout > 0, varargout{1} = R; end
end
