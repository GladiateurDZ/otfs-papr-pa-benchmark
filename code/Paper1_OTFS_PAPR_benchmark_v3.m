function results = Paper1_OTFS_PAPR_benchmark_v3(mode, varargin)
%PAPER1_OTFS_PAPR_BENCHMARK_V3  = v2 (unchanged) + two changes requested in review (03-Dec-2026, Claude):
%   (1) cfg.pa_os = true: in the BER simulations the Rapp PA acts on the L_os-times oversampled signal
%       (as in the PAPR/PSD analysis); the PA output is then band-limited back to the signal band and
%       resampled at the Nyquist rate before the channel. cfg.pa_os = false reproduces v2 exactly.
%   (2) mode 'evm': in-band EVM and mean-power change of every technique before the PA (CF distortion).
%PAPER1_OTFS_PAPR_BENCHMARK_V2  = v1 (Paper1_OTFS_PAPR_benchmark.m, unchanged) + a 5th technique:
%   iterative clipping and filtering (CF, distortion-based, no side information): the oversampled frame
%   is clipped at cfg.cf_cr_dB above its rms, filtered back to the signal band, and the ZP delay rows are
%   re-zeroed, cfg.cf_iter times. New file written by Claude, 03-Dec-2026, for the Physical Communication
%   version of Paper 1. All other code paths are those of v1 with the technique count generalised.
%PAPER1_OTFS_PAPR_BENCHMARK  Fair PAPR / BER benchmark of SLM, PTS and interleaving for ZP-OTFS.
%   N. Benadjina (OEB University) -- benchmark v4, prepared with Claude, 2026-11-28.
%
%   Paper1_OTFS_PAPR_benchmark('quick')   smoke test (~1-3 min)
%   Paper1_OTFS_PAPR_benchmark('ccdf')    PAPR CCDF with cfg.N_ccdf frames (no channel needed)
%   Paper1_OTFS_PAPR_benchmark('ber')     BER over EVA + Rapp PA, MRC and block-LMMSE detectors
%   Paper1_OTFS_PAPR_benchmark('psd')     PSD and ACLR after the PA (no channel), cfg.N_psd frames
%   Paper1_OTFS_PAPR_benchmark('ibo')     BER versus IBO at Es/N0 = cfg.SNR_ibo, required IBO for target BER
%   Name/value pairs override defaults, e.g.
%   Paper1_OTFS_PAPR_benchmark('ccdf','N_ccdf',2e4,'M',32)
%
%   Fixes relative to OTFS_PAPR_sim_v2.m / OTFS_compare_all_detectors.m:
%    - one QAM normalisation everywhere (UnitAveragePower = true at Tx and in every detector)
%    - delay taps are 0-based as in the reference package (zero delay is no longer merged with 1 sample)
%    - all EVA paths kept (9), fractional Doppler from Jakes, Delta_f = 30 kHz so EVA spans several taps
%    - MRC detector = reference Algorithm 2 (Thaj & Viterbo) with the m+(l-1) indexing restored
%    - side information is an index into tables known at Tx and Rx (SLM log2 U, PTS (V-1)log2 W, interleaving log2 K)
%    - PAPR measured on the L_os-times oversampled frame (band-limited interpolation)
%    - BER with a Rapp PA (IBO_dB, p) and an error-count stopping rule; corrected AWGN reference curve
if nargin < 1, mode = 'quick'; end
cfg = default_cfg();
for i = 1:2:numel(varargin), cfg.(varargin{i}) = varargin{i+1}; end
if strcmp(mode, 'quick')
    cfg.N_ccdf = 1000; cfg.min_frames = 8; cfg.max_frames = 8; cfg.chunk = 8;
    cfg.SNR_DB = [15 40]; cfg.tag = 'quick';
end
cfg  = derive(cfg);
tabs = make_tables(cfg);
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end
fprintf('=== Paper-1 benchmark (%s) : %s ===\n', mode, cfg.base);
fprintf('N=%d M=%d (ZP %d) %d-QAM  df=%.0f kHz  %s  v=%d km/h  kmax=%.2f  U=%d V=%d W=%d K=%d  L_os=%d\n', ...
    cfg.N, cfg.M, cfg.length_ZP, cfg.M_mod, cfg.delta_f/1e3, cfg.chan, cfg.speed_kmh, cfg.kmax, ...
    cfg.U, cfg.V, cfg.W, cfg.K, cfg.L_os);
results = struct('cfg', cfg);
if any(strcmp(mode, {'quick', 'ccdf'})), results.ccdf = run_ccdf(cfg, tabs); end
if any(strcmp(mode, {'quick', 'ber'})),  results.ber  = run_ber(cfg, tabs);  end
if strcmp(mode, 'psd'), results.psd = run_psd(cfg, tabs); end
if strcmp(mode, 'ibo'), results.ibo = run_ibo(cfg, tabs); end
if strcmp(mode, 'evm'), results.evm = run_evm(cfg, tabs); end
end

%% ======================================================================
function cfg = default_cfg()
cfg.N = 16; cfg.M = 64; cfg.M_mod = 16; cfg.length_ZP = 8;
cfg.delta_f = 30e3; cfg.fc = 4e9; cfg.speed_kmh = 500; cfg.chan = 'EVA'; cfg.integer_doppler = false;
cfg.U = 16; cfg.V = 4; cfg.W = 4; cfg.K = 16; cfg.L_os = 4;
cfg.N_ccdf = 1e5;
cfg.SNR_DB = 0:5:30; cfg.IBO_dB = 5; cfg.rapp_p = 2;
cfg.min_frames = 200; cfg.max_frames = 2000; cfg.target_err = 300; cfg.chunk = 100;
cfg.omega = 0.8; cfg.n_ite_MRC = 15;
cfg.table_seed = 2026; cfg.sim_seed = 1;
cfg.out_dir = 'Paper1_results'; cfg.tag = '';
cfg.N_psd = 2000; cfg.IBO_psd = [3 5 7];
cfg.IBO_grid = 3:1:10; cfg.SNR_ibo = 30; cfg.ber_targets = [1e-3 5e-4];
cfg.cf_cr_dB = 6; cfg.cf_iter = 4;
cfg.pa_os = true; cfg.N_evm = 2000;
end

function cfg = derive(cfg)
assert(cfg.W <= 4, 'W must be <= 4 (phase set {1,-1,j,-j})');
assert(mod(cfg.N, cfg.V) == 0, 'N must be divisible by V');
cfg.M_data = cfg.M - cfg.length_ZP;
cfg.data_grid = zeros(cfg.M, cfg.N); cfg.data_grid(1:cfg.M_data, :) = 1;
cfg.data_idx = find(cfg.data_grid(:) > 0);
cfg.Nd = numel(cfg.data_idx); cfg.M_bits = log2(cfg.M_mod); cfg.Nb = cfg.Nd * cfg.M_bits;
cfg.Fn = dftmtx(cfg.N) / sqrt(cfg.N);
cfg.techs = {'Original', 'SLM', 'PTS', 'Interleaving', 'CF'};
cfg.SI_bits = [0, log2(cfg.U), (cfg.V-1)*log2(cfg.W), log2(cfg.K), 0];
cfg.kmax = (cfg.speed_kmh/3.6) * cfg.fc / 299792458 / (cfg.delta_f / cfg.N);
if isempty(cfg.tag), t = ''; else, t = ['_' cfg.tag]; end
cfg.stamp = datestr(now, 'yyyymmdd_HHMMSS');
cfg.base = sprintf('P1_%s_N%d_M%d_Q%d_U%d_V%d_K%d_%s%s', cfg.chan, cfg.N, cfg.M, cfg.M_mod, ...
    cfg.U, cfg.V, cfg.K, cfg.stamp, t);
end

function tabs = make_tables(cfg)
% Candidate tables shared by transmitter and receiver (only an index is signalled)
s  = RandStream('mt19937ar', 'Seed', cfg.table_seed);
ph = [1 -1 1i -1i];
tabs.slm = ph(randi(s, 4, cfg.M, cfg.N, cfg.U));  tabs.slm(:, :, 1) = 1;   % u = 1 -> original
nc = cfg.W^(cfg.V-1); B = ones(nc, cfg.V);
for c = 0:nc-1
    d = c;
    for v = 2:cfg.V, B(c+1, v) = ph(mod(d, cfg.W) + 1); d = floor(d / cfg.W); end
end
tabs.pts_B   = B;                                         % exhaustive PTS, b_1 = 1
tabs.pts_blk = ceil((1:cfg.N) / (cfg.N / cfg.V));         % Doppler column -> adjacent sub-block
tabs.perm = zeros(cfg.Nd, cfg.K); tabs.perm(:, 1) = (1:cfg.Nd)';
for k = 2:cfg.K, tabs.perm(:, k) = randperm(s, cfg.Nd)'; end
end

%% ======================================================================
function [Xc, info, papr_os, papr_ny] = apply_techs(cfg, tabs, X, d)
Fn = cfg.Fn; L = cfg.L_os; MN = cfg.M * cfg.N;
nT = numel(cfg.techs); Xc = cell(1, nT); info = ones(1, nT);
Xc{1} = X;
% --- SLM: U element-wise phase tables
S = zeros(MN, cfg.U);
for u = 1:cfg.U, S(:, u) = reshape((X .* tabs.slm(:, :, u)) * Fn', [], 1); end
[~, u] = min(papr_cols(os_sig(S, L))); Xc{2} = X .* tabs.slm(:, :, u); info(2) = u;
% --- PTS: V adjacent Doppler-column sub-blocks, exhaustive search over W^(V-1) phase vectors
Sv = zeros(MN, cfg.V);
for v = 1:cfg.V, Sv(:, v) = reshape((X .* (tabs.pts_blk == v)) * Fn', [], 1); end
Y = os_sig(Sv, L) * tabs.pts_B.';
[~, c] = min(papr_cols(Y)); Xc{3} = X .* tabs.pts_B(c, tabs.pts_blk); info(3) = c;
% --- Interleaving: K symbol permutations
S = zeros(MN, cfg.K); Xk = zeros(cfg.M, cfg.N);
for k = 1:cfg.K
    Xk(cfg.data_idx) = d(tabs.perm(:, k)); S(:, k) = reshape(Xk * Fn', [], 1);
end
[~, k] = min(papr_cols(os_sig(S, L)));
Xk(cfg.data_idx) = d(tabs.perm(:, k)); Xc{4} = Xk; info(4) = k;
% --- CF: iterative clipping and filtering (no side information)
Xc{5} = clip_filter(cfg, X);
% --- final PAPR of the selected signals
papr_os = zeros(1, nT); papr_ny = zeros(1, nT);
for t = 1:nT
    s = reshape(Xc{t} * Fn', [], 1);
    papr_os(t) = papr_cols(os_sig(s, L)); papr_ny(t) = papr_cols(s);
end
end

function Xg = clip_filter(cfg, X)
% Iterative clipping and filtering on the L_os-oversampled frame; ZP delay rows re-zeroed each iteration
L = cfg.L_os; n = cfg.M*cfg.N; h = n/2;
s = reshape(X * cfg.Fn', [], 1); Xg = X;
for it = 1:cfg.cf_iter
    so = os_sig(s, L);
    A = 10^(cfg.cf_cr_dB/20) * sqrt(mean(abs(so).^2));
    m = abs(so) > A; so(m) = A * so(m) ./ abs(so(m));
    Fs = fft(so); s = ifft([Fs(1:h); Fs(end-h+1:end)]);           % back to the signal band, Nyquist rate
    Xg = reshape(s, cfg.M, cfg.N) * cfg.Fn; Xg(cfg.data_grid == 0) = 0;
    s = reshape(Xg * cfg.Fn', [], 1);
end
end

function Y = os_sig(S, L)
% band-limited L-times oversampling of each column (whole frame)
if L == 1, Y = S; return; end
n = size(S, 1); F = fft(S); h = n/2;
Y = ifft([F(1:h, :); zeros((L-1)*n, size(S, 2)); F(h+1:end, :)]);
end

function p = papr_cols(S)
P = abs(S).^2; p = 10*log10(max(P, [], 1) ./ mean(P, 1));
end

%% ======================================================================
function out = run_ccdf(cfg, tabs)
nT = numel(cfg.techs); F = cfg.N_ccdf; pos = zeros(F, nT); pny = zeros(F, nT); t0 = tic;
parfor f = 1:F
    rng(cfg.sim_seed*1e6 + f, 'twister');
    d = qammod(randi([0 1], cfg.Nb, 1), cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    X = zeros(cfg.M, cfg.N); X(cfg.data_idx) = d;
    [~, ~, po, pn] = apply_techs(cfg, tabs, X, d);
    pos(f, :) = po; pny(f, :) = pn;
end
th = 0:0.05:14;
ccdf_os = zeros(nT, numel(th)); ccdf_ny = zeros(nT, numel(th));
for t = 1:nT
    ccdf_os(t, :) = mean(pos(:, t) > th, 1); ccdf_ny(t, :) = mean(pny(:, t) > th, 1);
end
out = struct('papr_os', pos, 'papr_ny', pny, 'th', th, 'ccdf_os', ccdf_os, 'ccdf_ny', ccdf_ny, ...
    'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, [cfg.base '_CCDF']);
save([fn '.mat'], 'out', 'cfg', 'tabs');
% summary
probs = [1e-1 1e-2 1e-3 1e-4]; probs = probs(probs >= 10/F);
fid = fopen([fn '_summary.txt'], 'w');
for h = [1 fid]
    fprintf(h, '\nPAPR CCDF, %d frames, L_os=%d (Nyquist in brackets), elapsed %.0f s\n', F, cfg.L_os, out.elapsed_s);
    fprintf(h, '%-13s %6s %8s', 'Technique', 'SIbits', 'mean');
    lbl = compose('@%.0e', probs); fprintf(h, ' %11s', lbl{:}); fprintf(h, '\n');
    for t = 1:nT
        fprintf(h, '%-13s %6.0f %8.2f', cfg.techs{t}, cfg.SI_bits(t), mean(pos(:, t)));
        for p = probs
            fprintf(h, ' %5.2f(%4.2f)', quantile(pos(:, t), 1-p), quantile(pny(:, t), 1-p));
        end
        fprintf(h, '\n');
    end
end
fclose(fid);
% figure
fig = figure('Color', 'w', 'Position', [100 100 640 480]);
st = {'-', '--', '-.', ':', '-'};
for t = 1:nT
    semilogy(th, ccdf_os(t, :), st{t}, 'LineWidth', 2, 'DisplayName', ...
        sprintf('%s (SI %g b)', cfg.techs{t}, cfg.SI_bits(t))); hold on;
end
semilogy(th, ccdf_ny(1, :), 'k:', 'LineWidth', 1, 'DisplayName', 'Original, Nyquist (L=1)');
grid on; ylim([max(1/F, 1e-5) 1]); xlim([4 13]);
xlabel('PAPR_0 (dB)'); ylabel('Pr(PAPR > PAPR_0)');
title(sprintf('ZP-OTFS N=%d M=%d %d-QAM, L=%d, %d frames', cfg.N, cfg.M, cfg.M_mod, cfg.L_os, F));
legend('Location', 'southwest');
savefig(fig, [fn '.fig']); print(fig, [fn '.png'], '-dpng', '-r200'); print(fig, [fn '.eps'], '-depsc');
end

%% ======================================================================
function out = run_ber(cfg, tabs)
names = {'Original, no PA', 'Original + PA', 'SLM + PA', 'PTS + PA', 'Interleaving + PA', 'CF + PA'};
dets = {'MRC', 'Block-LMMSE'};
nS = numel(cfg.SNR_DB); nC = numel(names); nD = numel(dets);
err = zeros(nD, nC, nS); nfr = zeros(nS, 1); t0 = tic;
for is = 1:nS
    snr = cfg.SNR_DB(is);
    while true
        ch = cfg.chunk; base = nfr(is); e = zeros(ch, nD*nC);
        parfor f = 1:ch
            e(f, :) = ber_frame(cfg, tabs, snr, cfg.sim_seed*1e9 + is*1e7 + base + f);
        end
        err(:, :, is) = err(:, :, is) + reshape(sum(e, 1), nD, nC);
        nfr(is) = nfr(is) + ch;
        if nfr(is) >= cfg.max_frames || (nfr(is) >= cfg.min_frames && min(min(err(:, :, is))) >= cfg.target_err)
            break;
        end
    end
    b = err(:, :, is) / (nfr(is) * cfg.Nb);
    fprintf('SNR %2d dB, %4d frames | MRC: %s | LMMSE: %s | %.0f s\n', snr, nfr(is), ...
        sprintf('%.2e ', b(1, :)), sprintf('%.2e ', b(2, :)), toc(t0));
end
ber = err ./ reshape(nfr * cfg.Nb, 1, 1, nS);
snr_lin = 10.^(cfg.SNR_DB/10); k = cfg.M_bits;
ber_awgn = (4/k) * (1 - 1/sqrt(cfg.M_mod)) * qfunc(sqrt(3*snr_lin/(cfg.M_mod-1)));   % Es/N0 input
out = struct('names', {names}, 'dets', {dets}, 'err', err, 'frames', nfr, 'ber', ber, ...
    'ber_awgn', ber_awgn, 'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, [cfg.base '_BER_IBO' num2str(cfg.IBO_dB)]);
save([fn '.mat'], 'out', 'cfg', 'tabs');
fid = fopen([fn '_summary.txt'], 'w');
fprintf(fid, 'BER, %s, Rapp PA p=%g IBO=%g dB, Es/N0 per data symbol\n', cfg.chan, cfg.rapp_p, cfg.IBO_dB);
for dI = 1:nD
    fprintf(fid, '\n%s\nSNR\tframes\t%s\tAWGN\n', dets{dI}, strjoin(names, '\t'));
    for is = 1:nS
        fprintf(fid, '%d\t%d\t%s%.3e\n', cfg.SNR_DB(is), nfr(is), sprintf('%.3e\t', ber(dI, :, is)), ber_awgn(is));
    end
end
fclose(fid);
fig = figure('Color', 'w', 'Position', [100 100 1100 450]); mk = {'-ko', '-o', '-s', '-d', '-^', '-v'};
for dI = 1:nD
    subplot(1, 2, dI);
    for c = 1:nC
        semilogy(cfg.SNR_DB, squeeze(ber(dI, c, :)), mk{c}, 'LineWidth', 1.8, 'DisplayName', names{c}); hold on;
    end
    semilogy(cfg.SNR_DB, ber_awgn, 'k--', 'DisplayName', 'AWGN 16-QAM'); grid on;
    ylim([1e-5 1]); xlabel('E_s/N_0 (dB)'); ylabel('BER');
    title(sprintf('%s, %s, IBO = %g dB', dets{dI}, cfg.chan, cfg.IBO_dB)); legend('Location', 'southwest');
end
savefig(fig, [fn '.fig']); print(fig, [fn '.png'], '-dpng', '-r200'); print(fig, [fn '.eps'], '-depsc');
end

function out = ber_frame(cfg, tabs, snr_db, seed)
rng(seed, 'twister');
bits = randi([0 1], cfg.Nb, 1);
d = qammod(bits, cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
X = zeros(cfg.M, cfg.N); X(cfg.data_idx) = d;
[Xc, info] = apply_techs(cfg, tabs, X, d);
ch = gen_channel(cfg);
[gs, Lset] = gen_gs(cfg, ch);
H_tf = gen_Htf(cfg, gs, Lset);
nu = permute(reshape(gs.', cfg.M, cfg.N, []), [2 1 3]);       % nu(n,m,l) = gs(l, m+(n-1)M)
no = 10^(-snr_db/10);
noise = sqrt(no/2) * (randn(cfg.M*cfg.N, 1) + 1i*randn(cfg.M*cfg.N, 1));
cases = [1 0; 1 1; 2 1; 3 1; 4 1; 5 1];                              % [technique, PA on]
E = zeros(2, size(cases, 1));
for c = 1:size(cases, 1)
    t = cases(c, 1);
    s = reshape(Xc{t} * cfg.Fn', [], 1);
    if cases(c, 2), s = pa_apply(cfg, s); end
    r = apply_channel(cfg, gs, Lset, s) + noise;
    E(1, c) = sum(undo_demod(cfg, tabs, mrc_dt(cfg, r, H_tf, nu, Lset, no), t, info(t)) ~= bits);
    E(2, c) = sum(undo_demod(cfg, tabs, lmmse_block(cfg, r, gs, Lset, no), t, info(t)) ~= bits);
end
out = reshape(E, 1, []);
end

%% ======================================================================
function ch = gen_channel(cfg)
switch upper(cfg.chan)
    case 'EPA', d = [0 30 70 90 110 190 410];            p = [0 -1 -2 -3 -8 -17.2 -20.8];
    case 'EVA', d = [0 30 150 310 370 710 1090 1730 2510]; p = [0 -1.5 -1.4 -3.6 -0.6 -9.1 -7.0 -12.0 -16.9];
    case 'ETU', d = [0 50 120 200 230 500 1600 2300 5000]; p = [-1 -1 -1 0 0 0 -3 -5 -7];
    otherwise, error('unknown channel %s', cfg.chan);
end
Ts = 1 / (cfg.M * cfg.delta_f);
ch.l = round(d*1e-9 / Ts);                                     % 0-based delay taps
assert(max(ch.l) <= cfg.length_ZP, 'ZP (%d) shorter than max delay tap (%d)', cfg.length_ZP, max(ch.l));
pw = 10.^(p/10); pw = pw / sum(pw); P = numel(d);
ch.h = sqrt(pw) .* sqrt(1/2) .* (randn(1, P) + 1i*randn(1, P));
ch.k = cfg.kmax * cos(2*pi*rand(1, P));                        % Jakes, fractional Doppler
if cfg.integer_doppler, ch.k = round(ch.k); end
end

function [gs, Lset] = gen_gs(cfg, ch)
NM = cfg.N * cfg.M; q = 0:NM-1; gs = zeros(max(ch.l) + 1, NM);
for i = 1:numel(ch.h)
    gs(ch.l(i)+1, :) = gs(ch.l(i)+1, :) + ch.h(i) * exp(1i*2*pi*ch.k(i)*(q - ch.l(i))/NM);   % eq. (16) [R1]
end
Lset = unique(ch.l);
end

function r = apply_channel(cfg, gs, Lset, s)
NM = numel(s); r = zeros(NM, 1); q = (0:NM-1)';
for l = Lset
    idx = find(mod(q, cfg.M) >= l);                           % ZP per block, as G in [R1]
    r(idx) = r(idx) + gs(l+1, idx).' .* s(idx - l);
end
end

function H = gen_Htf(cfg, gs, Lset)
N = cfg.N; M = cfg.M; H = zeros(N, M); Fm = dftmtx(M) / sqrt(M);
for n = 1:N
    Gn = zeros(M);
    for l = Lset, m = (l+1):M; Gn(sub2ind([M M], m, m-l)) = gs(l+1, m + (n-1)*M); end
    H(n, :) = diag(Fm * Gn * Fm').';
end
end

function y = pa_apply(cfg, s)
% Rapp PA at Nyquist rate (v2) or on the oversampled signal followed by ideal band-limiting (v3)
if ~cfg.pa_os, y = rapp(s, cfg.IBO_dB, cfg.rapp_p); return; end
n = numel(s); h = n/2;
so = rapp(os_sig(s, cfg.L_os), cfg.IBO_dB, cfg.rapp_p);
F = fft(so); y = ifft([F(1:h); F(end-h+1:end)]);
end

function out = run_evm(cfg, tabs)
% In-band EVM (DD data bins, before the PA) and mean transmit power relative to the original frame
F = cfg.N_evm; nT = numel(cfg.techs); e = zeros(F, nT); pw = zeros(F, nT);
for f = 1:F
    rng(cfg.sim_seed*1e6 + 3e5 + f, 'twister');
    d = qammod(randi([0 1], cfg.Nb, 1), cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    X = zeros(cfg.M, cfg.N); X(cfg.data_idx) = d;
    [Xc, info] = apply_techs(cfg, tabs, X, d);
    for t = 1:nT
        Xr = Xc{t};
        switch t
            case 2, Xr = Xr ./ tabs.slm(:, :, info(2));
            case 3, Xr = Xr ./ tabs.pts_B(info(3), tabs.pts_blk);
        end
        x = Xr(cfg.data_idx);
        if t == 4, y = zeros(size(x)); y(tabs.perm(:, info(4))) = x; x = y; end
        e(f, t) = sum(abs(x - d).^2) / sum(abs(d).^2);
        pw(f, t) = sum(abs(Xc{t}(:)).^2) / sum(abs(X(:)).^2);
    end
end
out = struct('evm_db', 10*log10(mean(e, 1)), 'pow_db', 10*log10(mean(pw, 1)), 'techs', {cfg.techs});
c1 = [cfg.techs; num2cell(out.evm_db)]; c2 = [cfg.techs; num2cell(out.pow_db)];
fprintf('EVM (dB, before PA, %d frames): %s\n', F, sprintf('%s %.2f; ', c1{:}));
fprintf('Mean power change (dB): %s\n', sprintf('%s %.3f; ', c2{:}));
save(fullfile(cfg.out_dir, [cfg.base '_EVM.mat']), 'out', 'cfg');
end

function y = rapp(x, ibo_db, p)
A = sqrt(10^(ibo_db/10) * mean(abs(x).^2));
y = x ./ (1 + (abs(x)/A).^(2*p)).^(1/(2*p));
end

function X_est = mrc_dt(cfg, r, H_tf, nu, Lset, no)
% Delay-time MRC, Algorithm 2 of Thaj & Viterbo (reference package), unit-power QAM
N = cfg.N; M = cfg.M; Mp = cfg.M_data; Fn = cfg.Fn; om = cfg.omega; Q = cfg.M_mod;
qm = @(x) qammod(qamdemod(x, Q, 'gray', 'UnitAveragePower', true), Q, 'gray', 'UnitAveragePower', true);
L = Lset + 1;
Y_tilda = reshape(r, M, N);
X_tf  = conj(H_tf) .* fft(Y_tilda).' ./ (abs(H_tf).^2 + no);   % single-tap TF initial estimate
X_est = qm(ifft(X_tf.') * Fn) .* cfg.data_grid;
x_t = (X_est * Fn').';
d_m = zeros(N, M); dy = Y_tilda.';
for m = 1:Mp, for l = L, d_m(:, m) = d_m(:, m) + abs(nu(:, m+l-1, l)).^2; end, end
for m = 1:M, for l = L, if m >= l, dy(:, m) = dy(:, m) - nu(:, m, l) .* x_t(:, m-l+1); end, end, end
x_old = x_t; e_prev = inf;
for ite = 1:cfg.n_ite_MRC
    for m = 1:Mp
        g = zeros(N, 1);
        for l = L, g = g + conj(nu(:, m+l-1, l)) .* dy(:, m+l-1); end
        c = x_old(:, m) + g ./ d_m(:, m);
        x_t(:, m) = (1-om)*c + om*(Fn' * qm(Fn*c));
        for l = L, dy(:, m+l-1) = dy(:, m+l-1) - nu(:, m+l-1, l) .* (x_t(:, m) - x_old(:, m)); end
        x_old(:, m) = x_t(:, m);
    end
    e = norm(dy);
    if ite > 1 && e >= e_prev, break; end
    e_prev = e;
end
X_est = (Fn * x_t).';
end

function X_est = lmmse_block(cfg, r, gs, Lset, no)
N = cfg.N; M = cfg.M; S = zeros(M, N);
for n = 1:N
    Gn = zeros(M);
    for l = Lset, m = (l+1):M; Gn(sub2ind([M M], m, m-l)) = gs(l+1, m + (n-1)*M); end
    rn = r((n-1)*M+1 : n*M);
    S(:, n) = (Gn'*Gn + no*eye(M)) \ (Gn'*rn);
end
X_est = S * cfg.Fn;
end

function b = undo_demod(cfg, tabs, X, t, k)
switch t
    case 2, X = X ./ tabs.slm(:, :, k);
    case 3, X = X ./ tabs.pts_B(k, tabs.pts_blk);
end
x = X(cfg.data_idx);
if t == 4, y = zeros(size(x)); y(tabs.perm(:, k)) = x; x = y; end
b = qamdemod(x, cfg.M_mod, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true);
b = b(:);
end

%% ======================================================================
function out = run_psd(cfg, tabs)
% Average periodogram of the L_os-oversampled frame after the Rapp PA; ACLR per technique and IBO
F = cfg.N_psd; L = cfg.L_os; MN = cfg.M*cfg.N; nfft = L*MN; ibos = cfg.IBO_psd; nI = numel(ibos);
nT = numel(cfg.techs); P = zeros(nfft, nT, nI+1); t0 = tic;                           % slice nI+1 = no PA
parfor f = 1:F
    rng(cfg.sim_seed*1e6 + 7e5 + f, 'twister');
    d = qammod(randi([0 1], cfg.Nb, 1), cfg.M_mod, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    X = zeros(cfg.M, cfg.N); X(cfg.data_idx) = d;
    Xc = apply_techs(cfg, tabs, X, d);
    Pf = zeros(nfft, nT, nI+1);
    for t = 1:nT
        s = os_sig(reshape(Xc{t} * cfg.Fn', [], 1), L);
        for i = 1:nI, Pf(:, t, i) = abs(fft(rapp(s, ibos(i), cfg.rapp_p))).^2; end
        Pf(:, t, nI+1) = abs(fft(s)).^2;
    end
    P = P + Pf;
end
P = fftshift(P / F, 1);
fr = (-nfft/2 : nfft/2-1).' / MN;                             % frequency in units of the signal bandwidth B
inb = abs(fr) < 0.5; up = fr >= 0.5 & fr < 1.5; lo = fr < -0.5 & fr >= -1.5;
ref = mean(P(inb, 1, nI+1));
aclr = zeros(nT, nI+1);
for t = 1:nT
    for i = 1:nI+1
        Pin = sum(P(inb, t, i));
        aclr(t, i) = 10*log10(0.5*(sum(P(up, t, i)) + sum(P(lo, t, i))) / Pin);
    end
end
out = struct('fr', fr, 'psd_db', 10*log10(P/ref + eps), 'aclr_db', aclr, 'ibos', ibos, 'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, [cfg.base '_PSD']);
save([fn '.mat'], 'out', 'cfg');
fid = fopen([fn '_summary.txt'], 'w');
for h = [1 fid]
    fprintf(h, '\nACLR (dB, mean of both adjacent channels), %d frames, L_os=%d, Rapp p=%g, elapsed %.0f s\n', ...
        F, L, cfg.rapp_p, out.elapsed_s);
    fprintf(h, '%-13s', 'Technique'); fprintf(h, '   IBO=%-4g', ibos); fprintf(h, '\n');
    for t = 1:nT, fprintf(h, '%-13s', cfg.techs{t}); fprintf(h, '   %8.2f', aclr(t, 1:nI)); fprintf(h, '\n'); end
end
fclose(fid);
fig = figure('Color', 'w', 'Position', [100 100 640 480]); st = {'-', '--', '-.', ':', '-'};
iI = find(ibos == 5, 1); if isempty(iI), iI = 1; end
for t = 1:nT
    plot(fr, out.psd_db(:, t, iI), st{t}, 'LineWidth', 1.6, 'DisplayName', ...
        sprintf('%s + PA (ACLR %.1f dB)', cfg.techs{t}, aclr(t, iI))); hold on;
end
plot(fr, out.psd_db(:, 1, nI+1), 'k-', 'LineWidth', 1, 'DisplayName', 'Original, no PA');
grid on; xlim([-2 2]); ylim([-60 5]); xlabel('Normalised frequency f/B'); ylabel('PSD (dB)');
title(sprintf('PSD after Rapp PA, IBO = %g dB', ibos(iI))); legend('Location', 'south');
savefig(fig, [fn '.fig']); print(fig, [fn '.png'], '-dpng', '-r200'); print(fig, [fn '.eps'], '-depsc');
end

function out = run_ibo(cfg, tabs)
% BER versus IBO at a fixed Es/N0 (common random numbers across IBO values)
ibos = cfg.IBO_grid; nI = numel(ibos); snr = cfg.SNR_ibo;
nC = numel(cfg.techs) + 1; err = zeros(2, nC, nI); nfr = zeros(nI, 1); t0 = tic;
for i = 1:nI
    c2 = cfg; c2.IBO_dB = ibos(i);
    while true
        ch = cfg.chunk; base = nfr(i); e = zeros(ch, 2*nC);
        parfor f = 1:ch
            e(f, :) = ber_frame(c2, tabs, snr, cfg.sim_seed*1e9 + 5e8 + base + f);
        end
        err(:, :, i) = err(:, :, i) + reshape(sum(e, 1), 2, nC);
        nfr(i) = nfr(i) + ch;
        if nfr(i) >= cfg.max_frames || (nfr(i) >= cfg.min_frames && min(err(1, 2:nC, i)) >= cfg.target_err)
            break;
        end
    end
    b = err(:, :, i) / (nfr(i) * cfg.Nb);
    fprintf('IBO %4.1f dB, %4d frames | MRC: %s | LMMSE: %s | %.0f s\n', ibos(i), nfr(i), ...
        sprintf('%.2e ', b(1, :)), sprintf('%.2e ', b(2, :)), toc(t0));
end
ber = err ./ reshape(nfr * cfg.Nb, 1, 1, nI);
req = nan(2, nC, numel(cfg.ber_targets));                      % required IBO (dB)
for dI = 1:2
    for c = 2:nC
        y = log10(squeeze(ber(dI, c, :)).'); 
        for j = 1:numel(cfg.ber_targets)
            yt = log10(cfg.ber_targets(j)); k = find(y <= yt, 1);
            if ~isempty(k) && k > 1
                req(dI, c, j) = ibos(k-1) + (yt - y(k-1)) * (ibos(k) - ibos(k-1)) / (y(k) - y(k-1));
            elseif ~isempty(k)
                req(dI, c, j) = ibos(1);
            end
        end
    end
end
names = {'Original, no PA', 'Original + PA', 'SLM + PA', 'PTS + PA', 'Interleaving + PA', 'CF + PA'};
out = struct('ibos', ibos, 'snr', snr, 'err', err, 'frames', nfr, 'ber', ber, 'req_ibo', req, ...
    'targets', cfg.ber_targets, 'names', {names}, 'elapsed_s', toc(t0));
fn = fullfile(cfg.out_dir, sprintf('%s_IBOsweep_SNR%d', cfg.base, snr));
save([fn '.mat'], 'out', 'cfg');
dets = {'MRC', 'Block-LMMSE'};
fid = fopen([fn '_summary.txt'], 'w');
for h = [1 fid]
    fprintf(h, '\nBER vs IBO at Es/N0 = %d dB (%s)\n', snr, cfg.chan);
    for dI = 1:2
        fprintf(h, '\n%s\nIBO\tframes\t%s\n', dets{dI}, strjoin(names, '\t'));
        for i = 1:nI, fprintf(h, '%g\t%d\t%s\n', ibos(i), nfr(i), sprintf('%.3e\t', ber(dI, :, i))); end
        for j = 1:numel(cfg.ber_targets)
            fprintf(h, 'Required IBO for BER=%.0e: %s\n', cfg.ber_targets(j), ...
                sprintf('%s %.2f dB; ', names{2}, req(dI, 2, j), names{3}, req(dI, 3, j), names{4}, req(dI, 4, j), names{5}, req(dI, 5, j), names{6}, req(dI, 6, j)));
        end
    end
end
fclose(fid);
fig = figure('Color', 'w', 'Position', [100 100 1100 450]); mk = {'-ko', '-o', '-s', '-d', '-^', '-v'};
for dI = 1:2
    subplot(1, 2, dI);
    for c = 1:nC, semilogy(ibos, squeeze(ber(dI, c, :)), mk{c}, 'LineWidth', 1.8, 'DisplayName', names{c}); hold on; end
    for j = 1:numel(cfg.ber_targets), yline(cfg.ber_targets(j), ':', 'HandleVisibility', 'off'); end
    grid on; xlabel('IBO (dB)'); ylabel('BER'); title(sprintf('%s, %s, E_s/N_0 = %d dB', dets{dI}, cfg.chan, snr));
    legend('Location', 'northeast');
end
savefig(fig, [fn '.fig']); print(fig, [fn '.png'], '-dpng', '-r200'); print(fig, [fn '.eps'], '-depsc');
end
