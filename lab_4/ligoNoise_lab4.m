% Simulate initial LIGO noise and compare its PSD with the design PSD
% Loads the initial LIGO design sensitivity (iLIGOSensitivity.txt; column
% 1: frequency in Hz, column 2: sqrt of the one-sided PSD). The PSD is 
% modified to be constant below
% 50 Hz and above 700 Hz so that the FIR filter does not need to reproduce
% the steep seismic wall. A noise realization is then generated with
% STATGAUSSNOISEGEN, its PSD is estimated with pwelch, and the target PSD
% is plotted on top of the estimate.
% Requires STATGAUSSNOISEGEN on the Matlab path.

% Daniel Rodriguez, October 2026

%% Noise parameters
sampFreq = 4096;        % Sampling frequency in Hz
sigDuration = 16;       % Length of the noise realization in seconds
nSamples = sigDuration*sampFreq;    % N
fltrOrdr = 1000;        % Order of the FIR filter
lowCutFreq = 50;        % S(f) -> S(50) for f <= 50 Hz
highCutFreq = 700;      % S(f) -> S(700) for f >= 700 Hz (end of BNS inspiral)

%% Load the design sensitivity
sensMat = load('iLIGOSensitivity.txt', '-ascii');
sensFreq = sensMat(:,1);                % Frequency (Hz)
sensPSD = sensMat(:,2).^2;              % One-sided PSD = ASD^2

figure;
loglog(sensFreq, sensMat(:,2));
xlabel('Frequency (Hz)');
ylabel('$\sqrt{S_n(f)}$', 'Interpreter', 'latex');
title('Initial LIGO design sensitivity (ASD)');

%% Modify the PSD at low and high frequencies
% The design PSD is not given at equally spaced frequencies; fir2 only
% needs the frequencies to be increasing
psdAtLow = interp1(sensFreq, sensPSD, lowCutFreq);
psdAtHigh = interp1(sensFreq, sensPSD, highCutFreq);
modPSD = sensPSD;
modPSD(sensFreq <= lowCutFreq) = psdAtLow;
modPSD(sensFreq >= highCutFreq) = psdAtHigh;

% Keep frequencies below Fs/2 and add f = 0 and f = Fs/2 (needed by fir2)
keepIdx = sensFreq > 0 & sensFreq < sampFreq/2;
freqVec = [0; sensFreq(keepIdx); sampFreq/2];
psdOneSided = [psdAtLow; modPSD(keepIdx); psdAtHigh];
psdTwoSided = psdOneSided/2;            % statgaussnoisegen needs 2-sided PSD

%% Generate the noise realization
timeVec = (0:(nSamples-1))/sampFreq;    % t = n/Fs, n = 0,...,N-1
outNoise = statgaussnoisegen(nSamples, [freqVec, psdTwoSided], ...
                             fltrOrdr, sampFreq);

figure;
plot(timeVec, outNoise);
xlabel('Time (sec)');
ylabel('Strain noise');
title('Simulated initial LIGO noise realization');

%% Estimate the PSD and compare with the target
% pwelch returns a one-sided PSD, so compare with the one-sided target
pwelchWin = sampFreq;                   % 1 sec segments (1 Hz resolution)
[pxx, f] = pwelch(outNoise, pwelchWin, [], [], sampFreq);

figure;
loglog(f, pxx);
hold on;
loglog(freqVec, psdOneSided, 'r', 'LineWidth', 1.5);
loglog(sensFreq, sensPSD, 'g--');
hold off;
xlim([1, sampFreq/2]);
ylim([1e-47, 1e-40]);
xlabel('Frequency (Hz)');
ylabel('One-sided PSD (1/Hz)');
legend('Estimated PSD (pwelch)', 'Target PSD (modified)', ...
       'Initial LIGO design PSD');
title('Simulated initial LIGO noise: estimated vs target PSD');
