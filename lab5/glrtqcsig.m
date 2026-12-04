function glrtVal = glrtqcsig(dataVec,timeVec,psdPosFreq,qcCoefs)
% GLRT for a quadratic chirp signal with unknown amplitude
% G = GLRTQCSIG(Y,X,PSD,C)
% Computes the GLRT G for the data vector Y when the signal is a quadratic
% chirp with known phase coefficients C = [a1, a2, a3] and unknown
% amplitude. X is the vector of time samples corresponding to Y, and PSD
% is the vector of 2-sided noise PSD values at the positive DFT
% frequencies (length floor(N/2)+1). With q = s/||s|| the unit norm
% template,
%   G = <Y, q>^2
% where <.,.> is the noise weighted inner product (INNERPRODPSD).
% Requires CRCBGENQCSIG, NORMSIG4PSD and INNERPRODPSD on the Matlab path.

% Daniel Rodriguez, December 2026

% Sampling frequency from the time samples
sampFreq = 1/(timeVec(2) - timeVec(1));

% Unit norm template. The SNR value given to crcbgenqcsig does not matter
% because the signal is normalized anyway.
sigVec = crcbgenqcsig(timeVec, 1, qcCoefs);
templateVec = normsig4psd(sigVec, sampFreq, psdPosFreq, 1);

% GLRT is the square of the inner product of the data with the template
llr = innerprodpsd(dataVec, templateVec, sampFreq, psdPosFreq);
glrtVal = llr^2;
