function sigVec = crcbgenlcsig(dataX,snr,lcParams)
% Generate a linear chirp signal
% S = CRCBGENLCSIG(X,SNR,P)
% Generates a linear chirp signal S. X is the vector of time stamps at
% which the samples of the signal are to be computed. SNR is the matched
% filtering signal-to-noise ratio of S (it sets the amplitude A so that
% the norm of S equals SNR) and P is the vector of three parameters
% [f0, f1, phi0] of the signal:
%   sin(2*pi*(f0*t + 0.5*f1*t^2) + phi0),
% where f0 is the starting frequency in Hz, f1 is the rate of increase of
% frequency in Hz/sec and phi0 is the initial phase in radians.
% Same form as CRCBGENQCSIG.

% Daniel Rodriguez, December 2026

phaseVec = 2*pi*(lcParams(1)*dataX + 0.5*lcParams(2)*dataX.^2) + lcParams(3);
sigVec = sin(phaseVec);
sigVec = snr*sigVec/norm(sigVec);
