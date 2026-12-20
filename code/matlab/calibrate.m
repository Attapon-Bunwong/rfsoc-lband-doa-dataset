function c = calibrate(kind, fold, data_dir, n_blocks)
% CALIBRATE  Recompute the paper's gain and phase calibration from the pilot captures (needs the full dataset, all 33
% pilots); reproduces calibration.json.
%
%   c = calibrate('multi_pilot', 3, 'D:/rfsoc_doa/data')    multi-pilot coefficients of fold 3
%   c = calibrate('boresight', [], 'D:/rfsoc_doa/data')     boresight-only coefficients
%
% The pilots are the captures with paper role "pilot and test" or "pilot only" in captures.json; fold f trains on
% every pilot not in its test list of calibration.json (the boresight pilot always included). Each pilot is
% mixed with the common 20 MHz software local oscillator and reduced to unit-modulus samples (paper eq. 6),
% xhat_n(t) = exp(j arg x_n(t)), over its first n_blocks blocks (default 30); the gain of each channel relative to
% channel 1 comes from the raw samples, g_n = |sum_t x_n(t) conj(x_1(t))| / sum_t |x_1(t)|^2 (eq. 7). Then
%   multi_pilot (eqs. 7, 11, 12): m_n = sum_t xhat_n(t) / sum_t xhat_1(t),  r_n = m_n a_1(Az_p, El_p) / a_n(Az_p, El_p),
%                           c_n = exp(-mean_p ln g_n) exp(-j arg sum_p r_n)
%   boresight (eqs. 8-9): c_n = (1 / g_n) conj(mean_t rho_n(t)) / |mean_t rho_n(t)|,
%                           rho_n(t) = xhat_n(t) conj(xhat_1(t))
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
        [~, rho, g] = unit_phasor_sums(ids{strcmp(role, 'pilot only')}, data_dir, n_blocks, setup);
        c = (1 ./ g) .* conj(rho) ./ abs(rho);                                             % (9)
    case 'multi_pilot'
        cal = jsondecode(fileread(fullfile(data_dir, 'calibration.json')));
        test = cal.multi_pilot([cal.multi_pilot.fold] == fold).test;
        el = setup.array.elements;  [~, o] = sort([el.channel]);
        E = [zeros(16, 1) [el(o).y_m]' [el(o).z_m]'];        % element positions (x, y, z), channel order, eq. (1)
        lambda = 299792458 / setup.carrier_hz;               % setup.wavelength_m is rounded
        acc = zeros(16, 1);  lg = zeros(16, 1);  np = 0;
        for i = 1:numel(ids)
            if ~any(strcmp(role{i}, {'pilot and test', 'pilot only'})) || any(strcmp(ids{i}, test)), continue; end
            [xsum, ~, g] = unit_phasor_sums(ids{i}, data_dir, n_blocks, setup);
            s = caps.(ids{i}).sources(1);
            xi = [cosd(s.el_deg) * cosd(s.az_deg); cosd(s.el_deg) * sind(s.az_deg); sind(s.el_deg)];   % unit vector toward the pilot
            a = exp(1i * 2 * pi / lambda * (E * xi));                                    % steering vector (1)
            acc = acc + (xsum / xsum(1)) * a(1) ./ a;                                      % (11)
            lg = lg + log(g);  np = np + 1;
        end
        c = exp(-lg / np) .* exp(-1i * angle(acc));                                        % (12)
    otherwise
        error('unknown calibration %s', kind);
end
end

function [xsum, rho_mean, g] = unit_phasor_sums(id, data_dir, n_blocks, setup)
% per-channel sum of xhat_n(t) (6) and mean of rho_n(t) (8), block by block, after the 20 MHz software LO, and the
% gain g_n (7) of every channel relative to channel 1 from the raw samples
file = fullfile(data_dir, id, 'iq.h5');
if ~isfile(file), error('%s missing: the calibration needs all 33 pilot captures of the full dataset (Zenodo)', file); end
info = h5info(file, '/iq');
xsum = zeros(16, 1);  rsum = zeros(16, 1);  csum = zeros(16, 1);  p1 = 0;  L = 0;
for b = 1:min(n_blocks, info.Dataspace.Size(4))
    iq = h5read(file, '/iq', [1 1 1 b], [2 32768 16 1]);
    x = permute(complex(double(iq(1, :, :)), double(iq(2, :, :))), [3 2 1]);             % [16 x 32768]
    lo = exp(-1i * 2 * pi * 20e6 * (L + (0:size(x, 2)-1)) / setup.sample_rate_hz);
    xh = exp(1i * angle(x .* lo));                                                          % (6)
    xsum = xsum + sum(xh, 2);
    rsum = rsum + sum(xh .* conj(xh(1, :)), 2);                                             % (8)
    csum = csum + sum(x .* conj(x(1, :)), 2);
    p1 = p1 + sum(abs(x(1, :)).^2);
    L = L + size(x, 2);
end
rho_mean = rsum / L;
g = abs(csum) / p1;                                                                         % (7)
end
