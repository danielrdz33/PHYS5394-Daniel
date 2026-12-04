% Estimate the SNR of the LR test for a linear chirp in colored Gaussian noise
% Modified version of DETEST/SNRcalc.m (Tasks: Set 1). The quadratic chirp
% is replaced by a linear chirp (CRCBGENLCSIG), one of the signals assigned
% in an earlier lab; the noise generation part is unchanged. The signal is
% normalized to a given SNR for the noise PSD
%   S(f) = (f-100)(300-f)/10000 + 1 for f in [100,300] Hz, 1 otherwise,
% and the SNR of the LR test is then estimated from data realizations under
% H0 (noise only) and H1 (signal + noise):
%   estimated SNR = (mean(LLR|H1) - mean(LLR|H0))/std(LLR|H0)
% The script also plots one data realization with the signal, the
% periodograms of the signal and data, and the spectrogram of the data.
% Requires CRCBGENLCSIG (in this folder) and STATGAUSSNOISEGEN, INNERPRODPSD
% and NORMSIG4PSD in the course_files subfolder (added to the path below).

% Daniel Rodriguez, December 2026

%% Course-provided functions and data (course_files subfolder)
courseDir = fullfile(fileparts(mfilename('fullpath')), 'course_files');
addpath(courseDir);

%% Data parameters
nSamples = 2048;        % N
sampFreq = 1024;        % Sampling frequency in Hz
timeVec = (0:(nSamples-1))/sampFreq;    % t = n/Fs, n = 0,...,N-1

%% Generate the signal that is to be normalized
f0 = 40;                % Starting frequency (Hz)
f1 = 60;                % Rate of increase of frequency (Hz/sec): 40 -> 160 Hz
phi0 = 0;               % Initial phase (rad)
% Amplitude value does not matter as it will be changed in the normalization
A = 1;
sigVec = crcbgenlcsig(timeVec, A, [f0, f1, phi0]);

%% Noise PSD
% Same PSD as in SNRcalc.m: the bandpass PSD of colGaussNoiseDemo.m with a
% constant added so that it is never zero
noisePSD = @(f) (f>=100 & f<=300).*(f-100).*(300-f)/10000 + 1;
% PSD at the positive DFT frequencies
dataLen = nSamples/sampFreq;            % Duration in sec
kNyq = floor(nSamples/2)+1;             % Number of positive DFT frequencies
posFreq = (0:(kNyq-1))*(1/dataLen);     % k/T, k = 0,...,kNyq-1
psdPosFreq = noisePSD(posFreq);

figure;
plot(posFreq, psdPosFreq);
axis([0, posFreq(end), 0, max(psdPosFreq)]);
xlabel('Frequency (Hz)');
ylabel('PSD ((data unit)^2/Hz)');
title('Two-sided noise PSD');

%% Normalize the signal to the given SNR
snr = 10;
sigVec = normsig4psd(sigVec, sampFreq, psdPosFreq, snr);

%% Estimate the SNR of the LR test from multiple data realizations
fltrOrdr = 500;         % Order of the FIR filter in statgaussnoisegen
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
title(['Estimated SNR = ', num2str(estSNR), ' (normalized to ', ...
       num2str(snr), ')']);

%% Plot one data realization and the signal
% dataVec holds the last H1 realization from the loop above
figure;
plot(timeVec, dataVec);
hold on;
plot(timeVec, sigVec, 'LineWidth', 1.5);
hold off;
xlabel('Time (sec)');
ylabel('Data');
legend('Data (signal + noise)', 'Signal');
title('Data realization for calculation of LR');

%% Periodograms of the signal and the data
% |DFT|^2 at the positive DFT frequencies
fftData = fft(dataVec);
fftSig = fft(sigVec);
pgData = abs(fftData(1:kNyq)).^2;
pgSig = abs(fftSig(1:kNyq)).^2;

figure;
plot(posFreq, pgData);
hold on;
plot(posFreq, pgSig, 'LineWidth', 1.5);
hold off;
xlabel('Frequency (Hz)');
ylabel('Periodogram');
legend('Data', 'Signal');
title('Periodogram of the signal and the data');

%% Spectrogram of the data
specWin = 64;           % Segment length (samples) for the spectrogram
specOvrlp = 60;         % Overlap between segments (samples)

figure;
spectrogram(dataVec, specWin, specOvrlp, [], sampFreq, 'yaxis');
title('Spectrogram of the data');
