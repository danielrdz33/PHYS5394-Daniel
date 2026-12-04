% GLRT and its significance for the three given data realizations
% Tasks: Set 4. Each of data1.txt, data2.txt and data3.txt is a time series
% sampled at 1024 Hz that contains colored Gaussian noise with the PSD of
% DETEST/SNRcalc.m,
%   S(f) = (f-100)(300-f)/10000 + 1 for f in [100,300] Hz, 1 otherwise,
% plus a quadratic chirp with a1 = 10, a2 = 3, a3 = 3 and unknown amplitude
% (possibly zero). The GLRT of each data realization is computed with
% GLRTQCSIG. M noise-only realizations (H0) are then generated, and the
% significance of each observed GLRT value is estimated as
%   alpha = Pr(GLRT >= observed GLRT | H0)
%         ~ (number of H0 trials with GLRT >= observed)/M
% M is increased until the estimated significance stabilizes.
% Requires GLRTQCSIG, CRCBGENQCSIG, NORMSIG4PSD, INNERPRODPSD and the files
% data1.txt, data2.txt, data3.txt in the course_files subfolder.
%
% Speed-up: STATGAUSSNOISEGEN redesigns the same FIR filter with fir2 on
% every call. Running this script under the profiler
%   profile on; glrtSignificance; profile viewer
% shows that the noise generation is where most of the time goes, so here
% the filter is designed once and all the H0 realizations are generated
% with a single fftfilt call on a matrix of WGN (one column per
% realization). This gives the same noise as STATGAUSSNOISEGEN.

% Daniel Rodriguez, December 2026

%% Course-provided functions and data (course_files subfolder)
courseDir = fullfile(fileparts(mfilename('fullpath')), 'course_files');
addpath(courseDir);

%% Parameters
sampFreq = 1024;        % Sampling frequency in Hz
qcCoefs = [10, 3, 3];   % Signal parameters [a1, a2, a3]
nDataFiles = 3;         % data1.txt, ..., data3.txt
fltrOrdr = 500;         % Order of the FIR filter used to generate the noise
mList = [100, 300, 1000, 3000, 10000, 30000];  % Number of H0 realizations M
nBatch = 1000;          % H0 realizations generated per fftfilt call

%% Noise PSD at the positive DFT frequencies
noisePSD = @(f) (f>=100 & f<=300).*(f-100).*(300-f)/10000 + 1;

%% GLRT for each given data realization
glrtObs = zeros(1, nDataFiles);
for n = 1:nDataFiles
    dataVec = load(fullfile(courseDir, ['data', num2str(n), '.txt']));
    dataVec = dataVec(:)';              % Row vector
    if n == 1
        % All three files have the same length, so set up the time samples
        % and PSD once
        nSamples = length(dataVec);         % N
        timeVec = (0:(nSamples-1))/sampFreq;
        dataLen = nSamples/sampFreq;
        kNyq = floor(nSamples/2)+1;
        posFreq = (0:(kNyq-1))*(1/dataLen);
        psdPosFreq = noisePSD(posFreq);
    end
    glrtObs(n) = glrtqcsig(dataVec, timeVec, psdPosFreq, qcCoefs);
    disp(['data', num2str(n), '.txt: GLRT = ', num2str(glrtObs(n))]);
end

%% GLRT values under H0 for the largest M
% FIR filter with T(f) = sqrt(PSD), designed once (as in statgaussnoisegen)
b = fir2(fltrOrdr, posFreq/(sampFreq/2), sqrt(psdPosFreq));

mMax = max(mList);
glrtH0 = zeros(1, mMax);
tic;
for startIdx = 1:nBatch:mMax
    idx = startIdx:min(startIdx+nBatch-1, mMax);
    % fftfilt filters each column of the WGN matrix
    noiseMat = sqrt(sampFreq)*fftfilt(b, randn(nSamples, length(idx)));
    for k = 1:length(idx)
        glrtH0(idx(k)) = glrtqcsig(noiseMat(:,k)', timeVec, psdPosFreq, qcCoefs);
    end
end
disp(['Time for ', num2str(mMax), ' H0 realizations = ', num2str(toc), ' sec']);

%% Significance vs M
% The first M values of glrtH0 are used for each M in mList
sigEst = zeros(length(mList), nDataFiles);
for iM = 1:length(mList)
    M = mList(iM);
    for n = 1:nDataFiles
        sigEst(iM, n) = sum(glrtH0(1:M) >= glrtObs(n))/M;
    end
end

% Table of significance vs M
disp('Estimated significance:');
disp(array2table([mList(:), sigEst], 'VariableNames', ...
     {'M', 'data1', 'data2', 'data3'}));

figure;
semilogx(mList, sigEst, 'o-', 'LineWidth', 1.5);
xlabel('Number of H_0 realizations M');
ylabel('Estimated significance \alpha');
legend('data1', 'data2', 'data3');
title('Significance of the observed GLRT vs M');

%% Distribution of the GLRT under H0
% Under H0 the GLRT is <n,q>^2 with <n,q> ~ N(0,1), so it follows a
% chi-squared distribution with 1 degree of freedom
xVals = linspace(0.01, max(glrtH0), 500);
chi2PDF = exp(-xVals/2)./sqrt(2*pi*xVals);

figure;
histogram(glrtH0, 'Normalization', 'pdf');
hold on;
plot(xVals, chi2PDF, 'r', 'LineWidth', 1.5);
for n = 1:nDataFiles
    xline(glrtObs(n), '--', ['data', num2str(n)], 'LineWidth', 1.5);
end
hold off;
set(gca, 'YScale', 'log');
xlabel('GLRT');
ylabel('Probability density');
legend('GLRT under H_0', '\chi^2_1 PDF', 'Location', 'north');  % keeps the data2 label visible
title(['GLRT under H_0 (M = ', num2str(mMax), ') and observed values']);

% Analytical significance for comparison: Pr(chi2_1 >= G) = erfc(sqrt(G/2))
disp(['Analytical significance (chi2_1): ', ...
      num2str(erfc(sqrt(glrtObs/2)))]);
