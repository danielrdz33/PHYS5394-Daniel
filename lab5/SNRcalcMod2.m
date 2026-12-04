% Estimate the SNR of the LR test for a linear chirp in initial LIGO noise
% Modified version of DETEST/SNRcalc.m (Tasks: Set 2). The signal is a
% linear chirp (CRCBGENLCSIG) and the noise PSD is the initial LIGO design
% sensitivity in iLIGOSensitivity.txt (column 1: frequency in Hz, column 2:
% sqrt of the one-sided PSD). The design PSD is given at irregularly spaced
% frequencies, so it is interpolated with interp1 to the positive DFT
% frequencies. As in the earlier lab, the PSD is made
% constant below 50 Hz and above 700 Hz so that the FIR filter in
% STATGAUSSNOISEGEN does not need to reproduce the steep seismic wall.
% The signal is normalized to a given SNR and the SNR of the LR test is
% estimated from data realizations under H0 and H1:
%   estimated SNR = (mean(LLR|H1) - mean(LLR|H0))/std(LLR|H0)
% Requires CRCBGENLCSIG (in this folder) and STATGAUSSNOISEGEN, INNERPRODPSD,
% NORMSIG4PSD and iLIGOSensitivity.txt in the course_files subfolder (added
% to the path below).

% Daniel Rodriguez, December 2026

%% Course-provided functions and data (course_files subfolder)
courseDir = fullfile(fileparts(mfilename('fullpath')), 'course_files');
addpath(courseDir);

%% Data parameters
sampFreq = 4096;        % Sampling frequency in Hz (LIGO band extends to kHz)
dataLen = 2;            % Duration in sec
nSamples = dataLen*sampFreq;            % N
timeVec = (0:(nSamples-1))/sampFreq;    % t = n/Fs, n = 0,...,N-1

%% Generate the signal that is to be normalized
f0 = 50;                % Starting frequency (Hz)
f1 = 100;               % Rate of increase of frequency (Hz/sec): 50 -> 250 Hz
phi0 = 0;               % Initial phase (rad)
% Amplitude value does not matter as it will be changed in the normalization
A = 1;
sigVec = crcbgenlcsig(timeVec, A, [f0, f1, phi0]);

%% Noise PSD: initial LIGO design sensitivity
lowCutFreq = 50;        % S(f) -> S(50) for f <= 50 Hz
highCutFreq = 700;      % S(f) -> S(700) for f >= 700 Hz

sensMat = load(fullfile(courseDir, 'iLIGOSensitivity.txt'), '-ascii');
sensFreq = sensMat(:,1);                % Frequency (Hz), irregularly spaced
sensPSD = sensMat(:,2).^2;              % One-sided PSD = ASD^2

% Positive DFT frequencies
kNyq = floor(nSamples/2)+1;             % Number of positive DFT frequencies
posFreq = (0:(kNyq-1))*(1/dataLen);     % k/T, k = 0,...,kNyq-1

% Interpolate the design PSD to the DFT frequencies. f = 0 is below the
% first tabulated frequency (interp1 returns NaN there), but it is replaced
% by the low frequency cutoff value below anyway.
psdOneSided = interp1(sensFreq, sensPSD, posFreq);
psdAtLow = interp1(sensFreq, sensPSD, lowCutFreq);
psdAtHigh = interp1(sensFreq, sensPSD, highCutFreq);
psdOneSided(posFreq <= lowCutFreq) = psdAtLow;
psdOneSided(posFreq >= highCutFreq) = psdAtHigh;
psdPosFreq = psdOneSided/2;             % innerprodpsd needs the 2-sided PSD

figure;
loglog(sensFreq, sensPSD/2, '.-');
hold on;
loglog(posFreq, psdPosFreq, 'LineWidth', 1.5);
hold off;
xlim([1, sampFreq/2]);
xlabel('Frequency (Hz)');
ylabel('Two-sided PSD (1/Hz)');
legend('Initial LIGO design PSD (tabulated)', ...
       'Interpolated to DFT frequencies (modified)');
title('Initial LIGO noise PSD');

%% Normalize the signal to the given SNR
snr = 10;
sigVec = normsig4psd(sigVec, sampFreq, psdPosFreq, snr);

%% Estimate the SNR of the LR test from multiple data realizations
fltrOrdr = 1000;        % Order of the FIR filter in statgaussnoisegen
nH0Data = 1000;         % Number of data realizations under H0
nH1Data = 1000;         % Number of data realizations under H1

% LLR (inner product of data with signal) under H0
llrH0 = zeros(1, nH0Data);
for lp = 1:nH0Data
    noiseVec = statgaussnoisegen(nSamples, [posFreq(:), psdPosFreq(:)], ...
                                 fltrOrdr, sampFreq);
    llrH0(lp) = innerprodpsd(noiseVec, sigVec, sampFreq, psdPosFreq);
end

% LLR under H1
llrH1 = zeros(1, nH1Data);
for lp = 1:nH1Data
    noiseVec = statgaussnoisegen(nSamples, [posFreq(:), psdPosFreq(:)], ...
                                 fltrOrdr, sampFreq);
    dataVec = noiseVec + sigVec;
    llrH1(lp) = innerprodpsd(dataVec, sigVec, sampFreq, psdPosFreq);
end

% Estimated SNR; it should be close to the normalization SNR. It comes out
% slightly larger because the first fltrOrdr samples of each noise
% realization from statgaussnoisegen are the filter start-up transient,
% where the noise has less power than the PSD says. Less noise power means
% a smaller std(LLR|H0) and so a slightly larger estimated SNR.
estSNR = (mean(llrH1) - mean(llrH0))/std(llrH0);
disp(['Normalization SNR = ', num2str(snr), ...
      ', estimated SNR = ', num2str(estSNR)]);

figure;
histogram(llrH0);
hold on;
histogram(llrH1);
hold off;
xlabel('LLR');
ylabel('Counts');
legend('H_0', 'H_1');
title(['iLIGO noise: estimated SNR = ', num2str(estSNR), ...
       ' (normalized to ', num2str(snr), ')']);

%% Plot one data realization and the signal
figure;
plot(timeVec, dataVec);
hold on;
plot(timeVec, sigVec, 'LineWidth', 1.5);
hold off;
xlabel('Time (sec)');
ylabel('Strain');
legend('Data (signal + noise)', 'Signal');
title('Data realization in initial LIGO noise');
