% Whiten the test data and look for the mystery signal
% Loads testData.txt (column 1: sampling times, column 2: data values),
% which contains colored Gaussian noise plus a mystery signal added after
% t = 5 sec. The signal-free part of the data is used to estimate the noise
% PSD with pwelch, and that estimate is used to design a whitening FIR
% filter with transfer function T(f) = 1/sqrt(S(f)), emulating
% STATGAUSSNOISEGEN. The whitening is done by the local function
% WHITENDATA at the end of this file. It then plots the spectrograms and
% time series of the data before and after whitening.

% Daniel Rodriguez, October 2026

%% Load the data
dataMat = load('testData.txt');
timeVec = dataMat(:,1)';                % Sampling times
dataVec = dataMat(:,2)';                % Data values
nSamples = length(dataVec);             % N
sampFreq = 1/(timeVec(2)-timeVec(1));   % 1/Delta
disp(['Sampling frequency = ', num2str(sampFreq), ' Hz, N = ', ...
      num2str(nSamples), ' samples']);

%% Analysis parameters
sigStartTime = 5.0;     % The mystery signal is added after this time (sec)
transientTime = 0.5;    % Skip the start-up transient at the start of the data (sec)
pwelchWin = 256;        % Segment length (samples) used by pwelch
fltrOrdr = 500;         % Order of the whitening FIR filter

%% Estimate the noise PSD from the signal-free part of the data
noiseIdx = timeVec >= transientTime & timeVec < sigStartTime;
[pxx, freqVec] = pwelch(dataVec(noiseIdx), pwelchWin, [], [], sampFreq);
% pwelch gives a one-sided PSD; the two-sided PSD is half of it
psdVals = [freqVec(:), pxx(:)/2];

figure;
plot(freqVec, pxx);
xlabel('Frequency (Hz)');
ylabel('PSD');
title(['Estimated noise PSD (one-sided), ', num2str(transientTime), ...
       ' \leq t < ', num2str(sigStartTime), ' sec']);

%% Whiten the data
whtndData = whitendata(dataVec, psdVals, fltrOrdr, sampFreq);

% Check: the whitened noise should have unit variance and a flat PSD
noiseIdxW = timeVec >= transientTime + fltrOrdr/sampFreq & timeVec < sigStartTime;
disp(['Std. dev. of whitened noise = ', num2str(std(whtndData(noiseIdxW)))]);
[pxxW, fW] = pwelch(whtndData(noiseIdxW), pwelchWin, [], [], sampFreq);

figure;
plot(fW, pxxW);
hold on;
plot(fW, (2/sampFreq)*ones(size(fW)), 'r', 'LineWidth', 1.5);
hold off;
xlabel('Frequency (Hz)');
ylabel('PSD');
legend('Estimated PSD of whitened noise', 'Unit-variance WGN (one-sided = 2/F_s)');
title('PSD of the whitened data (signal-free part)');

%% Spectrograms before and after whitening
specWin = 128;          % Segment length (samples) for the spectrogram
specOvrlp = 120;        % Overlap between segments (samples)

figure;
subplot(2, 1, 1);
spectrogram(dataVec, specWin, specOvrlp, [], sampFreq, 'yaxis');
title('Spectrogram: data before whitening');
subplot(2, 1, 2);
spectrogram(whtndData, specWin, specOvrlp, [], sampFreq, 'yaxis');
title('Spectrogram: data after whitening');

%% Time series before and after whitening
figure;
subplot(2, 1, 1);
plot(timeVec, dataVec);
xline(sigStartTime, 'r--', 'Signal start');
xlabel('Time (sec)');
ylabel('Data');
title('Data before whitening');
subplot(2, 1, 2);
plot(timeVec, whtndData);
xline(sigStartTime, 'r--', 'Signal start');
xlabel('Time (sec)');
ylabel('Whitened data');
title('Data after whitening');

%% Local function
function whtndData = whitendata(dataVec,psdVals,fltrOrdr,sampFreq)
% Whiten data using a given 2-sided noise PSD
% Y = WHITENDATA(X,PSD,O,Fs)
% Whitens the data X using an FIR filter of order O with transfer function
% T(f) = 1/sqrt(PSD(f)). Fs is the sampling frequency of X. PSD is an
% M-by-2 matrix containing frequencies and the corresponding 2-sided PSD
% values in the first and second columns respectively. The frequencies
% must start from 0 and end at Fs/2. If X is noise with this PSD, Y is
% white Gaussian noise with unit variance. Emulates STATGAUSSNOISEGEN.

% Design FIR filter with T(f) = 1/square root of the noise PSD
freqVec = psdVals(:,1);
sqrtPSD = sqrt(psdVals(:,2));
b = fir2(fltrOrdr, freqVec/(sampFreq/2), 1./sqrtPSD);

% Filter the data; dividing by sqrt(Fs) undoes the sqrt(Fs) factor in
% STATGAUSSNOISEGEN so that whitened noise has unit variance
whtndData = fftfilt(b, dataVec)/sqrt(sampFreq);
end
