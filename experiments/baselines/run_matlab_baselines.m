% SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
% SPDX-License-Identifier: MPL-2.0
% MATLAB baselines with the specifications and the JSON contract of run_scipy_baselines.py.
% Writes results/matlab_baselines.json, which run_phasecraft_baselines.jl --audit-external certifies.
% Needs Signal Processing Toolbox (firpm, firls, designfilt) and DSP System Toolbox (firgr, firminphase, firhalfband).
% A design that fails is written as an error of that case; nothing is filled in.
function run_matlab_baselines()
    lp = [0 0.40 0.52 1]; mp = [0 0.40 0.56 1]; pass = [1 1 0 0];  % band edges over the Nyquist frequency
    hp = [0 25 45 24000] / 24000;
    cases = {
        'lpf_minimax_65',            7, 'firpm',                       @() firpm(64, lp, pass)
        'lpf_minimax_65_designfilt', 7, 'designfilt equiripple',       @() equiripple(64, 0.40, 0.52)
        'lpf_ls_65',                 7, 'firls',                       @() firls(64, lp, pass)
        'hpf_narrow_257',            3, 'firpm',                       @() firpm(256, hp, [0 0 1 1])
        'hpf_narrow_1025',           3, 'firpm',                       @() firpm(1024, hp, [0 0 1 1])
        'minphase_pd_63',            5, 'firpm + firminphase, no lift',      @() minphase(firpm(62, mp, pass, [1 10]), 0)
        'minphase_pd_63_lifted',     5, 'firpm + -100 dB lift + firminphase', @() minphase(firpm(62, mp, pass, [1 10]), 1e-10)
        'minphase_pd_63_direct',     5, 'firgr minphase',              @() firgr(62, mp, pass, [1 10], 'minphase')
        'halfband_decim_31',         7, 'firhalfband',                 @() firhalfband(30, 0.40)
    };
    out = cell(1, size(cases, 1));
    for i = 1:size(cases, 1)
        [name, reps, note, design] = cases{i, :};
        try
            taps = design();
            t = median_ms(design, reps);
            out{i} = sprintf(['{"case": "%s", "n_taps": %d, "synth_median_ms": %.17g, "note": "%s",\n' ...
                '     "taps_f64": [%s],\n     "taps_q1_23_int": [%s]}'], name, numel(taps), t, note, ...
                strjoin(compose_list('%.17g', taps), ', '), strjoin(compose_list('%d', quantize_q1_23(taps)), ', '));
            fprintf('%-26s ok (%s)\n', name, note);
        catch err
            out{i} = sprintf('{"case": "%s", "note": "%s", "error": %s}', name, note, jsonencode(err.message));
            fprintf('%-26s FAILED: %s\n', name, err.message);
        end
    end
    path = fullfile(fileparts(mfilename('fullpath')), 'results', 'matlab_baselines.json');
    fid = fopen(path, 'w');
    tool = 'MATLAB';
    if exist('OCTAVE_VERSION', 'builtin'), tool = 'GNU Octave'; end  % local syntax check only; never labelled MATLAB
    fprintf(fid, ['{\n  "tool": "%s",\n  "version": %s,\n  "os": "%s",\n  "arch": "%s",\n' ...
        '  "coeff_format": "Q1.23",\n  "cases": [\n    %s\n  ]\n}\n'], ...
        tool, jsonencode(version), computer(), computer('arch'), strjoin(out, sprintf(',\n    ')));
    fclose(fid);
    fprintf('Wrote %s\n', path);
end

function c = compose_list(fmt, x)
    c = arrayfun(@(v) sprintf(fmt, v), x(:).', 'UniformOutput', false);
end

function h = equiripple(order, fp, fs)
    d = designfilt('lowpassfir', 'FilterOrder', order, 'PassbandFrequency', fp, 'StopbandFrequency', fs, ...
        'DesignMethod', 'equiripple');
    h = d.Coefficients;
end

% Spectral factor of |H|^2 + lift. Without a lift, the stopband zeros of h are double zeros of |H|^2 on the unit
% circle, and firminphase must be told how many there are.
function h = minphase(proto, lift)
    p = conv(proto, fliplr(proto));
    p(numel(proto)) = p(numel(proto)) + lift;
    if lift > 0
        h = firminphase(p);
        return
    end
    pairs = nnz(abs(abs(roots(proto)) - 1) < 1e-6);
    for nz = [2 * pairs, pairs]  % the documentation does not say whether a double zero counts once or twice
        h = firminphase(p, nz);
        if numel(h) == numel(proto), return, end
    end
    error('firminphase returned %d taps instead of %d', numel(h), numel(proto))
end

% Round half to even written out, so it does not depend on the release of MATLAB
function q = quantize_q1_23(taps)
    x = taps * 2^23;
    q = round(x);
    tie = abs(x - fix(x)) == 0.5;
    q(tie) = 2 * round(x(tie) / 2);
    q = max(-2^23, min(2^23 - 1, q));
end

% One discarded call, then the median, as in the other two runners
function t = median_ms(f, reps)
    f();
    ts = zeros(1, reps);
    for k = 1:reps
        s = tic; f(); ts(k) = 1e3 * toc(s);
    end
    t = median(ts);
end
