function c = calibrate(kind, fold, data_dir, n_blocks)
% CALIBRATE  Recompute the paper's phase calibration from the pilot captures (needs the full dataset, all 33
% pilots); reproduces calibration.json.
%
%   c = calibrate('multi_pilot', 3, 'D:/rfsoc_doa/data')    multi-pilot coefficients of fold 3
%   c = calibrate('boresight', [], 'D:/rfsoc_doa/data')     boresight-only coefficients
%
% The pilots are the captures with paper role "pilot and test" or "pilot only" in captures.json; fold f trains on
% every pilot not in its test list of calibration.json (the boresight pilot always included). Each pilot is
% mixed with the common 20 MHz software local oscillator and reduced to unit-modulus samples (paper eq. 5),
% xhat_n(l) = exp(j arg x_n(l)), over its first n_blocks blocks (default 30). Then
%   multi_pilot (eqs. 6-7): m_n = sum_l xhat_n(l) / sum_l xhat_1(l),  r_n = m_n a_1(Az_p, El_p) / a_n(Az_p, El_p),
%                           c_n = exp(-j arg sum_p r_n)
%   boresight (eqs. 9-10):  c_n = conj(mean_l rho_n(l)) / |mean_l rho_n(l)|,  rho_n(l) = xhat_n(l) conj(xhat_1(l))
% Returns the 16 coefficients c (C = diag(c), applied as R_cal = C R C^H). Plain MATLAB, no toolboxes.

if nargin < 3 || isempty(data_dir), data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'data'); end
if nargin < 4 || isempty(n_blocks), n_blocks = 30; end
caps = jsondecode(fileread(fullfile(data_dir, 'captures.json')));
setup = jsondecode(fileread(fullfile(data_dir, 'setup.json')));
ids = fieldnames(caps);
role = repmat({''}, numel(ids), 1);
for i = 1:numel(ids)
    if isfield(caps.(ids{i}), 'paper'), role{i} = caps.(ids{i}).paper.role; end
end
switch kind
    case 'boresight'
        [~, rho] = unit_phasor_sums(ids{strcmp(role, 'pilot only')}, data_dir, n_blocks, setup);
        c = conj(rho) ./ abs(rho);
    case 'multi_pilot'
        cal = jsondecode(fileread(fullfile(data_dir, 'calibration.json')));
        test = cal.multi_pilot([cal.multi_pilot.fold] == fold).test;
        el = setup.array.elements;  [~, o] = sort([el.channel]);
        pos = [[el(o).y_m]' [el(o).z_m]'];
        lambda = 299792458 / setup.carrier_hz;               % setup.wavelength_m is rounded
        acc = zeros(16, 1);
        for i = 1:numel(ids)
            if ~any(strcmp(role{i}, {'pilot and test', 'pilot only'})) || any(strcmp(ids{i}, test)), continue; end
            xsum = unit_phasor_sums(ids{i}, data_dir, n_blocks, setup);
            s = caps.(ids{i}).sources(1);
            a = exp(1i * 2 * pi / lambda * (pos(:, 1) * cosd(s.el_deg) * sind(s.az_deg) + pos(:, 2) * sind(s.el_deg)));
            acc = acc + (xsum / xsum(1)) * a(1) ./ a;                                      % (6)
        end
        c = exp(-1i * angle(acc));                                                         % (7)
    otherwise
        error('unknown calibration %s', kind);
end
end

function [xsum, rho_mean] = unit_phasor_sums(id, data_dir, n_blocks, setup)
% per-channel sum of xhat_n(l) (5) and mean of rho_n(l) (9), block by block, after the 20 MHz software LO
file = fullfile(data_dir, id, 'iq.h5');
if ~isfile(file), error('%s missing: the calibration needs all 33 pilot captures of the full dataset (Zenodo)', file); end
info = h5info(file, '/iq');
xsum = zeros(16, 1);  rsum = zeros(16, 1);  L = 0;
for b = 1:min(n_blocks, info.Dataspace.Size(4))
    iq = h5read(file, '/iq', [1 1 1 b], [2 32768 16 1]);
    x = permute(complex(double(iq(1, :, :)), double(iq(2, :, :))), [3 2 1]);             % [16 x 32768]
    lo = exp(-1i * 2 * pi * 20e6 * (L + (0:size(x, 2)-1)) / setup.sample_rate_hz);
    xh = exp(1i * angle(x .* lo));                                                          % (5)
    xsum = xsum + sum(xh, 2);
    rsum = rsum + sum(xh .* conj(xh(1, :)), 2);                                             % (9)
    L = L + size(x, 2);
end
rho_mean = rsum / L;
end
