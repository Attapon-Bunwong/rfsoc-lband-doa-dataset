function varargout = demo(capture, varargin)
% DEMO  DOA estimation on one capture: calibration, BF / MVDR / MUSIC spatial spectra, peak search, error against
% the ground truth. Same scan grid, peak rules and calibration as the paper, so on the full captures (30 blocks) it
% reproduces the errors the paper reports (captures.json, field "paper").
%
%   demo('single_source_004')
%   demo('two_source_002', 'Plot', true)
%   demo('single_source_040', 'Calibration', 'boresight')
%
% Options: 'DataDir' (default: data/ of this repository), 'Blocks' (default 30), 'Calibration' ('multi_pilot',
% 'boresight' or 'none'), 'Fold' (1-5; default: the capture's fold in the paper, otherwise all five with the errors
% averaged, as in the paper), 'Plot' (true: BF, MVDR and MUSIC spectra with the true and estimated directions),
% 'View' ('azel': azimuth x elevation over the 70-deg scan cone, the default; 'uv': the U-V plane), 'Recompute'
% (true: recompute the calibration from the pilot captures with calibrate.m, as in the paper; needs the full
% dataset; default false: the coefficients of calibration.json, which are the same).
% Plain MATLAB (R2016b or newer), no toolboxes.

p = inputParser;
addParameter(p, 'DataDir', fullfile(fileparts(mfilename('fullpath')), '..', '..', 'data'));
addParameter(p, 'Blocks', 30);
addParameter(p, 'Calibration', 'multi_pilot');
addParameter(p, 'Fold', []);
addParameter(p, 'Plot', false);
addParameter(p, 'View', 'azel');
addParameter(p, 'Recompute', false);
parse(p, varargin{:});
o = p.Results;

cap = load_capture(capture, o.DataDir, o.Blocks);
m = cap.meta;
src = m.sources;
truth = [[src.az_deg]' [src.el_deg]'];
ns = size(truth, 1);
paper = struct();
if isfield(m, 'paper'), paper = m.paper; end
cal = jsondecode(fileread(fullfile(o.DataDir, 'calibration.json')));

switch o.Calibration
    case 'multi_pilot'
        if ~isempty(o.Fold), folds = o.Fold;
        elseif isfield(paper, 'fold'), folds = paper.fold;
        else, folds = 1:5;
        end
    otherwise
        folds = NaN;
end
nb = size(cap.x, 2) / 32768;
fprintf('%s (%s): %d blocks, calibration %s\n', cap.id, m.scenario, nb, o.Calibration);
for s = 1:ns, fprintf('  source %d: true Az %+6.1f  El %+5.1f\n', s, truth(s, 1), truth(s, 2)); end

% scan grid of the paper: theta in [-70, 70] deg (512) x phi in [0, 180] deg (1024), theta from the array normal
[ph, th] = meshgrid(deg2rad(linspace(0, 180, 1024)), deg2rad(linspace(-70, 70, 512)));
AZ = rad2deg(atan2(sin(th) .* cos(ph), cos(th)));
EL = rad2deg(asin(sin(th) .* sin(ph)));
E = [zeros(16, 1) [cap.setup.array.elements.y_m]' [cap.setup.array.elements.z_m]'];   % [16 x 3] positions (x, y, z), channel order
xi = @(az, el) [cosd(el(:)') .* cosd(az(:)'); cosd(el(:)') .* sind(az(:)'); sind(el(:)')];   % [3 x M] unit vectors toward the sources
lambda = 299792458 / cap.setup.carrier_hz;                     % c / carrier (setup.wavelength_m is rounded)
A = exp(1i * 2 * pi / lambda * (E * xi(AZ, EL)));              % [16 x Ngrid] steering vectors, eq. (1) of the paper
quad = @(M) reshape(real(sum(conj(A) .* (M * A), 1)), size(AZ));

algs = {'BF', 'MVDR', 'MUSIC'};
err = zeros(numel(folds), ns, 3);
est = cell(1, 3);
Pmax = zeros(1, 3);
for f = 1:numel(folds)
    if o.Recompute && ~strcmp(o.Calibration, 'none'), c = calibrate(o.Calibration, folds(f), o.DataDir);
    else, c = coefficients(cal, o.Calibration, folds(f)); end
    xc = cap.x .* c;
    R = (xc * xc') / size(xc, 2);
    [U, D] = eig((R + R') / 2);
    [~, ix] = sort(real(diag(D)), 'descend');
    Un = U(:, ix(ns+1:end));
    P = {quad(R), 1 ./ quad(inv(R)), 1 ./ quad(Un * Un')};
    for a = 1:3
        Pa = 10 * log10(max(P{a}, eps));
        Pmax(a) = max(Pa(:));
        Pa = Pa - Pmax(a);
        P{a} = Pa;
        pk = local_maxima_peaks(Pa, AZ, EL, ns, 2.0, -5);
        if size(pk, 1) >= ns
            est{a} = pk(best_assignment(truth(:, 1), truth(:, 2), pk(1:ns, :)), :); %#ok<AGROW>
        else
            for s = 1:ns
                [~, mi] = min(hypot(pk(:, 1) - truth(s, 1), pk(:, 2) - truth(s, 2)));
                est{a}(s, :) = pk(mi, :); %#ok<AGROW>
            end
        end
        err(f, :, a) = hypot(est{a}(:, 1) - truth(:, 1), est{a}(:, 2) - truth(:, 2));
    end
end
e = squeeze(mean(err, 1));
if ns == 1, e = e(:)'; end
if strcmp(o.Calibration, 'multi_pilot')
    fprintf('  %-6s error (deg), mean over fold(s) %s\n', '', mat2str(folds));
else
    fprintf('  %-6s error (deg)\n', '');
end
for a = 1:3
    fprintf('  %-6s %s\n', algs{a}, sprintf('%6.2f', e(:, a)));
end
if nargout > 0, varargout{1} = struct('truth', truth, 'error_deg', e, 'algorithms', {algs}); end

if o.Plot   % spectra of the last fold, in the style of the paper's figures
    FONT = 'Times New Roman'; FS = 8;
    % colour scales as in the paper's figures, dB relative to each spectrum's scan-grid peak: BF from -25 dB (its
    % sidelobes and nulls); MVDR and MUSIC each from the lowest value of its map (whole dB): their background is
    % flat to within 1-2 dB at a level that differs between captures
    mns = char(8722);  lbl = @(v) strrep(arrayfun(@num2str, v, 'UniformOutput', false), '-', mns);
    if strcmp(o.View, 'azel')   % regular 0.5-deg Az x El grid over the paper's 70-deg scan cone
        [X, Y] = meshgrid(-70:0.5:70);
        Ag = exp(1i * 2 * pi / lambda * (E * xi(X, Y)));
        qg = @(M) reshape(real(sum(conj(Ag) .* (M * Ag), 1)), size(X));
        S = {qg(R), 1 ./ qg(inv(R)), 1 ./ qg(Un * Un')};
        inside = (cosd(Y) .* sind(X)).^2 + sind(Y).^2 <= sind(70)^2;
        for a = 1:3
            Sa = 10 * log10(max(S{a}, eps)) - Pmax(a);
            Sa(~inside) = NaN;
            S{a} = Sa;
        end
        xy = @(d) d;
    else                        % U-V plane on the paper's scan grid
        X = cosd(EL) .* sind(AZ);  Y = sind(EL);  S = P;
        xy = @(d) [cosd(d(:, 2)) .* sind(d(:, 1)), sind(d(:, 2))];
    end
    CLIM = {[-25 0], [min(-3, floor(min(S{2}(:)))) 0], [min(-3, floor(min(S{3}(:)))) 0]};
    if isnan(folds(end)), foldtxt = ''; else, foldtxt = sprintf(', fold %d', folds(end)); end
    txy = xy(truth);
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.16 2.7]);
    xs = [0.065 0.36 0.655];
    for a = 1:3
        ax = axes(fig, 'Position', [xs(a) 0.16 0.235 0.66]);
        pcolor(ax, X, Y, S{a}); shading(ax, 'interp');
        caxis(ax, CLIM{a}); colormap(ax, parula);
        hold(ax, 'on');
        contour(ax, X, Y, S{a}, [-5 -5], 'w--', 'LineWidth', 1);
        exy = xy(est{a});
        plot(ax, txy(:, 1), txy(:, 2), 'x', 'Color', 'w', 'MarkerSize', 8, 'LineWidth', 3);     % true source: black x,
        plot(ax, txy(:, 1), txy(:, 2), 'x', 'Color', 'k', 'MarkerSize', 8, 'LineWidth', 1.5);   % thin white outline
        plot(ax, exy(:, 1), exy(:, 2), '+', 'Color', [0.9 0 0], 'MarkerSize', 8, 'LineWidth', 1.6);
        if strcmp(o.View, 'azel')
            axis(ax, 'equal'); xlim(ax, [-70 70]); ylim(ax, [-70 70]);
            set(ax, 'XTick', -60:30:60, 'XTickLabel', lbl(-60:30:60), 'YTick', -60:30:60, ...
                'YTickLabel', lbl(-60:30:60), 'XGrid', 'on', 'YGrid', 'on', 'GridColor', 'w', 'GridAlpha', 0.35);
            xlabel(ax, ['Azimuth (' char(176) ')']);
            if a == 1, ylabel(ax, ['Elevation (' char(176) ')']); else, ax.YTickLabel = {}; end
        else
            t = linspace(0, 2*pi, 361);
            plot(ax, cos(t), sin(t), 'k-', 'LineWidth', 0.6);
            axis(ax, 'equal'); xlim(ax, [-1 1]); ylim(ax, [-1 1]);
            set(ax, 'XTick', -1:1, 'XTickLabel', lbl(-1:1), 'YTick', -1:1, 'YTickLabel', lbl(-1:1));
            xlabel(ax, 'U = cos El sin Az');
            if a == 1, ylabel(ax, 'V = sin El'); else, ax.YTickLabel = {}; end
        end
        hold(ax, 'off');
        set(ax, 'FontName', FONT, 'FontSize', FS, 'FontWeight', 'bold', 'LabelFontSizeMultiplier', 1, ...
            'TitleFontSizeMultiplier', 1, 'LineWidth', 0.9, 'TickDir', 'in', 'Box', 'on', 'Layer', 'top');
        title(ax, algs{a});
        if true                 % a colour bar per column, the axis label on the last only
            step = 5;  if a > 1, step = 1 + (CLIM{a}(1) < -6); end
            tk = fliplr(0:-step:CLIM{a}(1));
            cb = colorbar(ax, 'Position', [xs(a) + 0.245, 0.16, 0.012, 0.66], 'Ticks', tk, 'TickLabels', lbl(tk), ...
                'FontName', FONT, 'FontSize', FS, 'FontWeight', 'bold', 'LineWidth', 0.9);
            if a == 3, cb.Label.String = 'Normalized power (dB)'; cb.Label.FontWeight = 'bold'; end
            ax.Position = [xs(a) 0.16 0.235 0.66];
        end
    end
    txt = {sprintf('%s: %d blocks, %s calibration%s', cap.id, nb, strrep(o.Calibration, '_', '-'), ...
        foldtxt), 'black x = true source, red + = matched estimate, dashed = -5 dB peak-detection threshold'};
    annotation(fig, 'textbox', [0 0.86 1 0.14], 'String', txt, 'EdgeColor', 'none', 'HorizontalAlignment', ...
        'center', 'FontName', FONT, 'FontSize', FS + 1, 'Interpreter', 'none');
end
end

function c = coefficients(cal, kind, fold)
switch kind
    case 'none'
        c = ones(16, 1);
    case 'boresight'
        c = complex(cal.boresight.re, cal.boresight.im);
    case 'multi_pilot'
        F = cal.multi_pilot([cal.multi_pilot.fold] == fold);
        c = complex(F.re, F.im);
    otherwise
        error('unknown calibration %s', kind);
end
c = c(:);
end

function peaks = local_maxima_peaks(P, AZ, EL, Kmax, min_sep_deg, rel_thresh_db)
% local maxima (8 neighbours, 2-cell margin) above rel_thresh_db, strongest first, closer than min_sep_deg to a
% stronger one removed; the first Kmax (the peak rules of the paper)
[nr, nc] = size(P);
ge = true(nr, nc);
for dr = -1:1
    for dc = -1:1
        if dr == 0 && dc == 0, continue; end
        S = -inf(nr, nc);
        r_src = max(1, 1-dr):min(nr, nr-dr);
        c_src = max(1, 1-dc):min(nc, nc-dc);
        S(r_src+dr, c_src+dc) = P(r_src, c_src);
        ge = ge & (P >= S);
    end
end
mask = false(nr, nc); mask(3:nr-2, 3:nc-2) = true;
[rs, cs] = find(ge & mask & (P >= rel_thresh_db));
idx = sub2ind([nr, nc], rs, cs);
[~, order] = sort(P(idx), 'descend');
azc = AZ(idx(order)); elc = EL(idx(order));
keep = true(numel(azc), 1);
for i = 1:numel(azc)
    if ~keep(i), continue; end
    for j = i+1:numel(azc)
        if keep(j) && hypot(azc(i) - azc(j), elc(i) - elc(j)) < min_sep_deg, keep(j) = false; end
    end
end
azc = azc(keep); elc = elc(keep);
if isempty(azc)
    [~, mi] = max(P(:)); peaks = [AZ(mi), EL(mi)];
else
    n = min(numel(azc), Kmax); peaks = [azc(1:n), elc(1:n)];
end
end

function assign = best_assignment(true_az, true_el, peaks)
Ns = numel(true_az);
P = perms(1:Ns);
best = Inf; assign = 1:Ns;
for p = 1:size(P, 1)
    cost = sum(hypot(peaks(P(p, :), 1) - true_az(:), peaks(P(p, :), 2) - true_el(:)));
    if cost < best, best = cost; assign = P(p, :); end
end
end
