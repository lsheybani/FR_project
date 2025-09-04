function             [rateHFOs coefVar fanoF example_HFOs params_HFOs checkEEG effective_firingrate] =...
    embedded_iModelEEG(range_nbNeurons, range_FiringFrequency, dist_neuron,...
    rgNeuron, max_dur_s, sampling_freq, snr_keles, fc_low, fc_high, filter_order,...
    threshold_nbAP, win_save_hfo_s, prc_random_save, theoretical_max_nbAP,...
    constant_decay, work_on_myriad, use_ones_template)



hfoBand         = [fc_low fc_high];                   % Hz
example_HFOs    = [];
params_HFOs     = [];
checkEEG        = [];

% Make AP
if work_on_myriad
    AP_template_files = dir('/home/skgthey/Scratch/data/unit_waveform/*.mat');
else
    AP_template_files = dir('C:\Users\laure\Documents\Research\FiringSequence\Analyses\KelesHFOs\unit_waveform\*.mat');
end
AP_template = [];
for i = 1 : length(AP_template_files)
    if work_on_myriad
        load(['/home/skgthey/Scratch/data/unit_waveform/' AP_template_files(i).name], 'mean_wf', 'sf');
    else
        load(['C:\Users\laure\Documents\Research\FiringSequence\Analyses\KelesHFOs\unit_waveform\' AP_template_files(i).name], 'mean_wf', 'sf');
    end
    temp = mean(mean_wf, 2);

    % Downsample to current sf
    % AP_template = [AP_template ; decimate(temp ./ max(temp), round(sf/sampling_freq))'];
    AP_template = [AP_template ; decimate(temp, round(sf/sampling_freq))'];
end
if isempty(AP_template)
    error('You have no template for APs')
end
sf = sampling_freq;

% Infer parameters
rateHFOs = nan(length(range_FiringFrequency), dist_neuron);
coefVar = rateHFOs;
fanoF = coefVar;
i_hfo = 1;
win_save_hfo = [round(win_save_hfo_s(1) * sf) : round(win_save_hfo_s(end) * sf)];
% save(['C:\Users\laure\Documents\Research\HFOnoise\Analyses\' savefilename])
% addpath('C:\Users\laure\Documents\Research\HFOnoise\code\')


nbNeurons = range_nbNeurons(rgNeuron);
exit_loop = 0;

for FF = 1 : length(range_FiringFrequency)
    disp(['FF=' num2str(FF)])
    if ~exit_loop

        firing_frequency = range_FiringFrequency(FF);

        % Define background noise based on Quiroga et al. (2004) Neural Computation
        % The median of the distribution must be equal to 0.25 * 0.6745 (see
        % equation in Quiroga et al.; median of ratio is equal to median of the
        % distribution divided by the same constant)

        % clear nbAP spk_sum idx_spk mu all_isi
        nbAP = round(max_dur_s * firing_frequency * nbNeurons);        % number of action potential per neuron

        if nbAP / (max_dur_s * sf) > threshold_nbAP     % this is an important assumption that can affect subsequent results, since it determines how many solution points have 0 incidence of HFOs

            rateHFOs(FF : length(range_FiringFrequency), 1 : dist_neuron)         = 0;
            exit_loop = 1;

        else

            % Calculate the total number of APs and redistribute them along an exponential distribution
            % Vary the mu parameter from 1 ("very" exponential) to the total number of AP ("almost" linear)
            mu = round(linspace(1, nbAP, dist_neuron));
            for rgSync = 1 : length(mu)

                if rgSync / 5 == round(rgSync/5)
                    disp(['rgNeuron = ' num2str(rgNeuron) '   -   Synchronization level ' num2str(rgSync) '/' num2str(length(mu))])
                end

                if ~exit_loop

                    clear all_isi
                    all_isi = expcdf(1:nbAP, mu(rgSync));

                    clear data sfreq

                    if work_on_myriad
                        lfp = '/home/skgthey/Scratch/data/UCL/templateEEG/templateEEG_notch50.mat';     % chosen because of visually low noise
                        baseline_lfp = load(lfp, 'eeg', 'sf');
                        eeg = baseline_lfp.eeg;
                        sfreq = baseline_lfp.sf;
                        data = eeg(1,:);     % you know that this trace is nice has has a unit
                        if length(data) / sfreq > max_dur_s
                            data = data(1 : max_dur_s * sfreq)';
                        end
                        clear baseline_lfp eeg
                    else
                        lfp = 'C:\Users\laure\Documents\Research\HFOnoise\Analyses\UCL\templateEEG_notch50.mat';     % chosen because of visually low noise
                        baseline_lfp = load(lfp, 'eeg', 'sf');
                        eeg = baseline_lfp.eeg;
                        sfreq = baseline_lfp.sf;
                        data = eeg(1,:);     % you know that this trace is nice has has a unit
                        if length(data) / sfreq > max_dur_s
                            data = data(1 : max_dur_s * sfreq)';
                        end
                        clear baseline_lfp eeg
                    end
                    if use_ones_template
                        data = datasample(min(data) : max(data), length(data))';
                    end
                    % [data sfreq] = iSimulateLFP(6, max_dur_s);

                    if sfreq > sf && round(sfreq / sf) == sfreq/sf && length(data) / sf > max_dur_s
                        [b_lp a_lp] = butter(filter_order, 2*(round(sf/2)-1)/sfreq,'low'); % coefficients of the low pass-filter. Filter at the Nyquist
                        data = filtfilt(b_lp, a_lp, data)'; % filtering (low-pass)
                        bkg = downsample(data, round(sfreq/sf));
                    elseif sfreq < sf
                        error('The loaded signal has a sampling frequency lower than expected')
                    elseif sfreq/sf ~= round(sfreq/sf)
                        error('The sampling frequency of the loaded signal must be at most a factor of the expected sampling frequency')
                    end

                    time_axis = length(bkg);
                    time_axis_s = length(bkg) / sf;
                    clear AP_template_temp
                    if ~use_ones_template
                        AP_template_temp = (mean(AP_template, 1) ./ max(mean(AP_template, 1))) .* (std(bkg, [], 2) * snr_keles);     % those who have only 1 sessions (P44, P58, P60) contribute less to the GA, but we assume it's negligeable.
                    else
                        AP_template_temp = (mean(AP_template, 1) ./ max(mean(AP_template, 1))) .* (1 * snr_keles);
                    end


                    % clear isi idx_spk
                    spk_sum = bkg;
                    % isi = all_isi{rgSync};
                    isi = all_isi;
                    isi = (isi ./ max(isi)) .* time_axis;                                       % normalize the cdf to the actual duration of virtual EEG
                    isi = [isi(1) diff(isi)];                                                   % transform the cdf into inter-spike intervals

                    % Add the APs to the background noise
                    isi = isi(randperm(length(isi), length(isi)));                              % these are the inter-spike intervals (shuffled) from a neuronal population with a given coef of variation to a population with evenly distributed APs
                    idx_spk_idx = round(cumsum(isi));
                    idx_spk = [];
                    [count_spk, all_spk] = groupcounts(idx_spk_idx');                           % you're not erasing all_spk, it gives the same values. Checked 2024-12-12

                    start_loop = find(all_spk ~= 0, 1);
                    for i = start_loop : length(count_spk)
                        if count_spk(i) > theoretical_max_nbAP
                            count_spk(i) = theoretical_max_nbAP;
                        end
                        idx_spk(all_spk(i)) = 2 - exp(-constant_decay * count_spk(i));
                    end

                    % Effective firing rate
                    effective_firingrate(FF, rgSync) = length(find(idx_spk ~= 0)) / max_dur_s;

                    clear conv_temp
                    for kk = 1 : length(idx_spk)
                        if idx_spk(kk) ~= 0
                            conv_temp(kk : kk+length(AP_template_temp)-1) = AP_template_temp .* idx_spk(kk);
                        end
                    end

                    % conv_temp = conv(idx_spk, AP_template_temp);                    % the convolution can add timeframes if an AP is inserted very late in the file
                    spk_sum = spk_sum + conv_temp(1 : length(spk_sum));        % this can lead to extremely high deflection, but then they would qualify for IEDs
                    clear conv_temp idx_spk count_spk all_spk idx_spk_idx start_loop

                    eeg_to_process(rgSync,:) = spk_sum;

                    coefVar(FF, rgSync)            = std(isi, [], 2) / mean(isi);                                 % coefficient of variation
                    fanoF(FF, rgSync)              = var(isi) / mean(isi);                                        % Fano factor
                end
            end

            % Delphos
            if work_on_myriad
                save_temp_file = ['/home/skgthey/Scratch/data/model/temp/temp_' num2str(rgNeuron)];
                save_vhdr(save_temp_file, eeg_to_process, sf);
                system(['/home/skgthey/Scratch/functions/Delphos/run_Delphos_cmd_line.sh /home/skgthey/Scratch/Matlab_Runtime/v95/ input_file ' [save_temp_file '.vhdr'] ' output_dir /home/skgthey/Scratch/data/model/temp/ start 0 duration ' num2str((size(eeg_to_process, 2) / sf) - 0.02) ' detection_type Osc freq_band_start 200 freq_band_end 499']);
                load(['/home/skgthey/Scratch/data/model/temp/temp_' num2str(rgNeuron) '_delphos.mat'], 'results')
            else
                save_temp_file = ['temp_' num2str(rgNeuron)];
                save_vhdr(save_temp_file, eeg_to_process, sf);
                system(['C:\Users\laure\Documents\Softwares\Delphos_cmd_line\Delphos_cmd_line.exe input_file ' [save_temp_file '.vhdr'] ' start 0 duration ' num2str((size(eeg_to_process, 2) / sf) - 0.02) ' detection_type Osc freq_band_start 200 freq_band_end 499']);
                load(['temp_' num2str(rgNeuron) '_delphos.mat'], 'results')
            end


            for rgSync = 1 : length(mu)
                rateHFOs(FF, rgSync)           = results.rates.Fast_Ripple(rgSync);

                if ~isnan(results.rates.Fast_Ripple(rgSync)) && results.rates.Fast_Ripple(rgSync) ~= 0
                    % Save examples of HFOs
                    idx_example_hfo = find(strcmp({results.markers.label}, 'Fast Ripple'));
                    sec_example_hfo = round([results.markers(idx_example_hfo).position] .* sf);

                    a = {results.markers(idx_example_hfo).channels};
                    numbers = str2double(extractAfter(string(a), 3));     % Number of the electrode, i.e., corresponding rgSync
                    clear middle_hfo
                    for h = 1 : length(sec_example_hfo)
                        random_save = datasample(1:round(100/prc_random_save),1);
                        if random_save == 1
                            if sec_example_hfo(h) + win_save_hfo(1) > 0 && sec_example_hfo(h) + win_save_hfo(end) < size(eeg_to_process, 2)
                                example_HFOs(i_hfo,:) = eeg_to_process(numbers(h), sec_example_hfo(h) + win_save_hfo);
                                params_HFOs(i_hfo,:) = [FF numbers(h)];
                                checkEEG(i_hfo,:) = eeg_to_process(numbers(h),:);
                                i_hfo = i_hfo + 1;
                            end
                        end
                    end
                end
            end
        end
    end
end


