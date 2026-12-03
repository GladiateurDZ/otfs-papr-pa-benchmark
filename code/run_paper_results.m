% run_paper_results.m -- reproduces every result of the paper (run from the folder code/).
% The parallel pool (Parallel Computing Toolbox) is used by parfor loops if available.
% Results are written to ./Paper1_results (copy them to ../results/... afterwards).
set(0, 'DefaultFigureVisible', 'off');
% PAPR CCDF (Fig. 2, Table 3), 2e4 frames, 5 techniques incl. clipping and filtering
Paper1_OTFS_PAPR_benchmark_v3('ccdf', 'N_ccdf', 2e4, 'tag', 'v3');
% PSD and ACLR (Fig. 3, Table 4), Rapp p = 2, 3, 10, IBO 3/5/7/9 dB, 2000 frames
for p = [2 3 10]
    Paper1_OTFS_PAPR_benchmark_v3('psd', 'rapp_p', p, 'IBO_psd', [3 5 7 9], 'tag', sprintf('v3_p%d', p));
end
% In-band EVM and power change of each technique (before the PA)
Paper1_OTFS_PAPR_benchmark_v3('evm', 'tag', 'v3');
% BER versus IBO at Es/N0 = 30 dB (Fig. 5, Tables 5-6), PA on the 4x oversampled signal, 1000 frames/point
for p = [2 10]
    Paper1_OTFS_PAPR_benchmark_v3('ibo', 'rapp_p', p, 'min_frames', 1000, 'max_frames', 2000, ...
        'target_err', 300, 'tag', sprintf('v3_p%d', p));
end
% NOTE: the CCDF/PSD/ACLR results in results/ccdf and results/psd were produced with the v2 script
% (code/legacy), which is identical to v3 for these modes (the v3 change only affects the BER modes).
% The BER-versus-SNR figure in results/ber_snr was produced with code/legacy/Paper1_OTFS_PAPR_benchmark.m
% (mode 'ber', PA at the Nyquist rate, four distortionless schemes).
