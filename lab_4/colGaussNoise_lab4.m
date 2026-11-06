% Generate colored Gaussian noise and examine its PSD, time series and PDF
% Generates realizations of colored Gaussian noise with a target two-sided
% PSD S(f) = (f-100)(300-f)/10000 for f in [100,300] Hz (zero otherwise),
% using STATGAUSSNOISEGEN (Wiener-Khinchin theorem: an FIR filter with
% transfer function T(f) = sqrt(S(f)) applied to white Gaussian noise).
% It estimates the PSD with pwelch for 1x, 2x and 4x the number of samples,
% compares a zoomed-in stretch of the colored noise with white Gaussian
% noise (WGN), and plots the histogram of the colored noise against a
% Normal PDF.
% Requires STATGAUSSNOISEGEN on the Matlab path.

% Daniel Rodriguez, October 2026

%% Noise parameters
sampFreq = 1024;        % Sampling frequency in Hz
nSamplesBase = 16384;   % Number of samples in the base realization
fltrOrdr = 500;         % Order of the FIR filter
pwelchWin = 256;        % Segment length (samples) used by pwelch

%% Target two-sided PSD
% Frequencies must run from 0 to sampFreq/2 for fir2
targetPSD = @(f) (f>=100 & f<=300).*(f-100).*(300-f)/10000;
freqVec = 0:0.1:(sampFreq/2);
psdVec = targetPSD(freqVec);

figure;
plot(freqVec, psdVec);
xlabel('Frequency (Hz)');
ylabel('PSD');
title('Target two-sided PSD');

%% Estimated PSD for increasing number of samples
% pwelch returns a one-sided PSD, which is 2 x the two-sided PSD, so the
% target is multiplied by 2 to compare like with like
sampMultList = [1, 2, 4];
nPlots = length(sampMultList);

figure;
for k = 1:nPlots
    nSamples = sampMultList(k)*nSamplesBase;    % N
    outNoise = statgaussnoisegen(nSamples, [freqVec(:), psdVec(:)], ...
                                 fltrOrdr, sampFreq);
    [pxx, f] = pwelch(outNoise, pwelchWin, [], [], sampFreq);

    subplot(nPlots, 1, k);
    plot(f, pxx);
    hold on;
    plot(freqVec, 2*psdVec, 'r', 'LineWidth', 1.5);
    hold off;
    xlabel('Frequency (Hz)');
    ylabel('PSD');
    legend('Estimated (pwelch, one-sided)', 'Target (one-sided = 2 x two-sided)');
    title(['Estimated PSD: N = ', num2str(nSamples), ' samples (', ...
           num2str(nSamples/sampFreq), ' sec)']);
end

%% Colored noise vs WGN time series
% Uses the base number of samples; the WGN is scaled to the same variance
nSamples = nSamplesBase;
timeVec = (0:(nSamples-1))/sampFreq;                % t = n/Fs, n = 0,...,N-1
outNoise = statgaussnoisegen(nSamples, [freqVec(:), psdVec(:)], ...
                             fltrOrdr, sampFreq);
wgnNoise = std(outNoise)*randn(1, nSamples);

zoomWin = [2, 2.1];                                 % Zoom window in sec
figure;
subplot(2, 1, 1);
plot(timeVec, outNoise, '.-');
xlim(zoomWin);
xlabel('Time (sec)');
ylabel('Noise');
title('Colored Gaussian noise (zoomed in)');
subplot(2, 1, 2);
plot(timeVec, wgnNoise, '.-');
xlim(zoomWin);
xlabel('Time (sec)');
ylabel('Noise');
title('White Gaussian noise with the same variance (zoomed in)');

%% Histogram of the colored noise vs Normal PDF
% Skip the filter start-up transient (first fltrOrdr samples)
noiseSteady = outNoise((fltrOrdr+1):end);
muNoise = mean(noiseSteady);
sigNoise = std(noiseSteady);
xVals = linspace(muNoise-5*sigNoise, muNoise+5*sigNoise, 500);
normPDF = exp(-(xVals-muNoise).^2/(2*sigNoise^2))/(sqrt(2*pi)*sigNoise);

figure;
histogram(noiseSteady, 'Normalization', 'pdf');
hold on;
plot(xVals, normPDF, 'r', 'LineWidth', 1.5);
hold off;
xlabel('Noise value');
ylabel('Probability density');
legend('Colored noise histogram', ['Normal PDF (\mu = ', ...
       num2str(muNoise, 2), ', \sigma = ', num2str(sigNoise, 3), ')']);
title('Histogram of colored Gaussian noise');
