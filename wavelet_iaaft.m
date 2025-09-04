function wavelet_shuffled = wavelet_iaaft(original_signal, numIterations, fc_low, Fs, prc_diff)
% wavelet_iaaft: Generate surrogate EEG-like signals using Wavelet IAAFT
%
% Inputs:
%   original_signal : 1D signal (EEG trace)
%   numIterations   : Number of IAAFT iterations (default = 100)
%   fc_low          : Lowest frequency of interest (Hz)
%   Fs              : Sampling frequency (Hz)
%   prc_diff        : Convergence threshold (default = 0.01)
%
% Output:
%   wavelet_shuffled : Surrogate version of input signal

if nargin < 2, numIterations = 100; end
if nargin < 5, prc_diff = 0.01; end

eps_val = 1e-12;  % Stability constant for log

% Step 0: Max decomposition level
% In wavelet transform, levels correspond to frequency bands. The higher
% the level, the lower the frequency band. max_level determines the lowest
% frequency band of interest.
max_level = floor(log2(Fs / fc_low));
max_level = max(1, min(max_level, 6));

% Step 1: Wavelet decomposition (using db45 for finer frequency separation)
wavelet_type = 'db45';  % Daubechies wavelet with 45 vanishing moments
[C_orig, L] = wavedec(original_signal, max_level, wavelet_type);
C = C_orig;

% Step 2: Precompute sorted coefficients for each detail subband
num_levels = length(L) - 1;
sorted_subbands = cell(num_levels, 1);
for level = 1:num_levels-1
    idx1 = sum(L(1:level)) + 1;
    idx2 = sum(L(1:level+1));
    sorted_subbands{level} = sort(C_orig(idx1:idx2));
end

% Step 3: Initial phase randomization (detail subbands only)
for level = 1:num_levels-1
    idx1 = sum(L(1:level)) + 1;
    idx2 = sum(L(1:level+1));
    coeff = C(idx1:idx2);
    
    coeff = coeff - mean(coeff);
    ft = fft(coeff);
    random_phase = exp(1i * 2 * pi * rand(size(ft)));
    randomized = real(ifft(abs(ft) .* random_phase));
    
    randomized = randomized * std(coeff) / std(randomized);
    C(idx1:idx2) = randomized + mean(coeff);
end

% Track convergence metrics
kl_trace_amp = nan(1, numIterations);
kl_trace_psd = nan(1, numIterations);

% Step 4: Iterative Wavelet-IAAFT
for iter = 1:numIterations
    C(1:L(1)) = C_orig(1:L(1));  % Fix approximation coefficients - low frequency components will not be shuffled

    for level = 1:num_levels-1
        idx1 = sum(L(1:level)) + 1;
        idx2 = sum(L(1:level+1));
        coeff = C(idx1:idx2);

        % 4a: Amplitude adjustment (subband rank)
        [~, sort_idx] = sort(coeff);
        [~, rev_idx] = sort(sort_idx);
        coeff_sorted = sorted_subbands{level};
        coeff = coeff_sorted(rev_idx);

        % 4b: Spectrum matching (FFT phase)
        ft = fft(coeff);
        original_ft = fft(C_orig(idx1:idx2));
        coeff = real(ifft(abs(original_ft) .* exp(1i * angle(ft))));

        C(idx1:idx2) = coeff;
    end

    % Step 5: Reconstruct signal
    wavelet_shuffled = waverec(C, L, wavelet_type);

    % Step 6: Convergence check (no amplitude matching yet)
    % Histogram-based amplitude distribution
    [hist_orig, ~] = hist(abs(original_signal), 100);
    [hist_shuf, ~] = hist(abs(wavelet_shuffled), 100);
    hist_orig = hist_orig / sum(hist_orig) + eps_val;
    hist_shuf = hist_shuf / sum(hist_shuf) + eps_val;

    % PSD (Welch)
    [psd_orig, ~] = pwelch(original_signal, [], [], [], Fs);
    [psd_shuf, ~] = pwelch(wavelet_shuffled, [], [], [], Fs);
    psd_orig = psd_orig / sum(psd_orig) + eps_val;
    psd_shuf = psd_shuf / sum(psd_shuf) + eps_val;

    % KL divergence
    kl_amp = sum(hist_orig .* log(hist_orig ./ hist_shuf));
    kl_psd = sum(psd_orig .* log(psd_orig ./ psd_shuf));
    kl_trace_amp(iter) = kl_amp;
    kl_trace_psd(iter) = kl_psd;

    % fprintf('Iter %3d: KL_amp = %.6f, KL_psd = %.6f\n', iter, kl_amp, kl_psd);

    % If PSD is sufficiently matched, proceed to amplitude matching
    if kl_psd < prc_diff
        fprintf('✅ Converged at iteration %d, now performing amplitude rank matching.\n', iter);

        % 🆕 Time-domain amplitude rank matching (IAAFT step)
        [~, sort_idx] = sort(wavelet_shuffled);
        [~, rev_idx] = sort(sort_idx);
        sorted_original = sort(original_signal);
        wavelet_shuffled = sorted_original(rev_idx);

        % ✅ Final RMS-based rescaling to match total power
        orig_rms = rms(original_signal);
        surrogate_rms = rms(wavelet_shuffled);
        wavelet_shuffled = wavelet_shuffled * (orig_rms / surrogate_rms);

        break;
    end
end

% % Optional plot
% figure;
% semilogy(kl_trace_amp, 'r', 'LineWidth', 2); hold on;
% semilogy(kl_trace_psd, 'b', 'LineWidth', 2);
% xlabel('Iteration'); ylabel('KL Divergence');
% legend('Amplitude', 'PSD'); grid on;
% title('KL Divergence Over Iterations');

end
