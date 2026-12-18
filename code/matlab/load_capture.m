function cap = load_capture(capture, data_dir, n_blocks)
% LOAD_CAPTURE  Read a capture of the RFSoC L-Band DOA Chamber Dataset.
%
%   cap = load_capture('single_source_004')            all blocks
%   cap = load_capture('single_source_004', [], 30)    only the first 30 blocks (as in the paper)
%   cap = load_capture('data/two_source_002', 'D:/rfsoc_doa/data')
%
% Returns a struct with
%   id            capture id
%   x             complex double [16 x n_blocks*32768]: one snapshot per column, blocks concatenated
%   block_time_s  start time of each block (s)
%   meta          the capture's entry in captures.json (sources and their ground truth, settings, paper use)
%   setup         setup.json (array geometry, receiver settings)
% data_dir defaults to the data/ folder of this repository. Plain MATLAB (R2016b or newer), no toolboxes.

if nargin < 2 || isempty(data_dir)
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'data');
end
[~, id] = fileparts(strip(capture, 'right', '/'));
file = fullfile(data_dir, id, 'iq.h5');
info = h5info(file, '/iq');
nb_file = info.Dataspace.Size(4);
if nargin < 3 || isempty(n_blocks), n_blocks = nb_file; end
nb = min(n_blocks, nb_file);

iq = h5read(file, '/iq', [1 1 1 1], [2 32768 16 nb]);          % int16 [2 x 32768 x 16 x nb] (I/Q, sample, channel, block)
x = complex(double(iq(1, :, :, :)), double(iq(2, :, :, :)));
x = reshape(permute(x, [3 2 4 1]), 16, []);                     % [16 x 32768*nb]

cap.id = id;
cap.x = x;
cap.block_time_s = h5read(file, '/block_time_s', 1, nb);
meta = jsondecode(fileread(fullfile(data_dir, 'captures.json')));
cap.meta = meta.(id);
cap.setup = jsondecode(fileread(fullfile(data_dir, 'setup.json')));
end
