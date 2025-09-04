
%% Notes
% The typical distribution of neuronal firing is "highly skewed and long
% tailed". see Roxin et al. (2011) J Neurosci. A Weibull
% distribution seems to approximate this (function wblpdf)

% In Liebe et al. (2025) Nat Neurosci: firing rate goes from (median) 1.81 - 4.25
% IQR max: 7.46
% Hence, we chose 0-20 Hz to get a margin and see what can be expected from
% higher sampling frequency



%% Script
% Input parameters
clear all
work_on_myriad = 0;

if ~work_on_myriad
    addpath('C:\Users\laure\Documents\MATLAB\scripts\HFOs\new\')
    addpath('C:\Users\laure\Documents\Research\HFOnoise\code\')
    addpath('C:\Users\laure\Documents\Softwares\Delphos_cmd_line\')
    cd('C:\Users\laure\Documents\Research\HFOnoise\Analyses\Delphos\')
end
eeglab
clear ALLCOM CURRENTSTUDY globalvars PLUGINLIST STUDY tmpEEG

savefilename                    = 'Model_wDelphos.mat';
% savefilename                    = '/home/skgthey/Scratch/results/model/Model_wDelphos.mat';

range_nbNeurons                 = round(linspace(1, 2000, 50));       % range of neurons that you want to check
range_FiringFrequency           = linspace(1, 20, 50);                % lowest firing frequency within that neuronal population
dist_neuron                     = 50;                                 % number of bins for the degree of inter-neuronal synchronization; it automatically goes from a "very" exponential to a "almost" linear distribution of inter-spike intervals

max_dur_s                       = 480;                                % to avoid crashing
sampling_freq                   = 6000;                               % this is the sampling frequency that you wish. The loaded LFP will be resampled to that frequency
snr_keles                       = 5.95;                               % see Keles et al. (2024) Scientific Data
fc_low                          = 200;                                % frequency range for HFOs detection
fc_high                         = 499;                                % frequency range for HFOs detection
filter_order                    = 2;
threshold_nbAP                  = Inf;                                % ratio nbAP / length(bkg). Above this threshold, we consider that there is too many APs. % this is an important assumption that can affect subsequent results, since it determines how many solution points have 0 incidence of HFOs. So better put to Inf
% noise_amplitude                 = 0.9;                              % percentage of the amplitude of AP_amplitude
win_save_hfo_s                  = [-0.5 0.5];
prc_random_save                 = 0.001;                          % percentage of HFOs that you want to save. Expressed in % [0-100]
prc_neurons_reach_2             = 99.999;                             % this is the percentage of 2 that will be reached by the theoretical maximal number of neurons
use_ones_template               = 1;


% Get the distribution of APs amplitude
% This gives you the normalized amplitude (y-axis) of APs for different
% number of neurons (x-axis) that fire simultaneously. The amplitude tends
% towards 2, but cannot be equal to 2, since this would mean that 2 neurons
% that are localized exactly at the same place are also firing
% simultaneously
% Waveforms can be captured for neurons within 200 microm from the
% electrode's tip (Harris et al., 2016, Nat Neurosci). We assume a total
% number of cortical neurons of 16 billions (Herculano-Houzel, 2009,
% Frontiers in Human Neuroscience) and a cortical volume of
% 310000000000000 microm3 (3.1 x 10^14) (Henery and Mayhew, 1989, J Anat),
% thus a density of 5.16 x 10^-5 per micrometer. A sphere of 200 micrometer
% of radius has a volume of 33510322 micrometer^3 and thus can encompass up
% to 1.73 x 10^3. So the exponential should tends towards 2 when the number
% of neurons is equal to that number.
theoretical_max_nbAP = round(((16*10^9) / (3.1*10^14)) * 33510322);                  % that's the maximal number of APs within 1 timeframe, but not for a whole recording!
constant_decay = -(log(1 - (prc_neurons_reach_2 / 100)) / theoretical_max_nbAP);     % The relationship between amplitude and distance to the soma is the inverse of an exponential (Pettersen and Einevoll (2008) Biophysical J)

for rgNeuron = 1 : length(range_nbNeurons)

    disp(['Loop ' num2str(rgNeuron) '/' num2str(length(range_nbNeurons))])

    [rateHFOs coefVar fanoF example_HFOs params_HFOs checkEEG effective_firingrate] =...
        embedded_iModelEEG(range_nbNeurons, range_FiringFrequency, dist_neuron,...
        rgNeuron, max_dur_s, sampling_freq, snr_keles, fc_low, fc_high, filter_order,...
        threshold_nbAP, win_save_hfo_s, prc_random_save, theoretical_max_nbAP,...
        constant_decay, work_on_myriad, use_ones_template);

    HFOs_rate(rgNeuron,:,:) = rateHFOs;
    varCoef(rgNeuron,:,:) = coefVar;
    FanoFactor(rgNeuron,:,:) = fanoF;
    random_example_HFOs{rgNeuron} = example_HFOs;
    parameters_HFOs{rgNeuron} = params_HFOs;
    checkEEGs{rgNeuron} = checkEEG;
    effectiveFF(rgNeuron,:,:) = effective_firingrate;

end

save(savefilename, '-v7.3')
