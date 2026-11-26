function cfg = uuvNavConfig()
% UUVNAVCONFIG  Settings for UuvNavFilter. Replace example INS/A error values
% with values from your instruments or independent reference runs.
cfg.historySec = 60;                         % maximum measurement age [s]
cfg.rangeStdM = 20 / sqrt(3);                % uniform +/-20 m
cfg.bearingStdDeg = 20 / sqrt(3);            % uniform +/-20 deg
cfg.depthDifferenceStdM = 0;                 % standard deviation [m]
cfg.insPosWalkM = [0.04; 0.04];              % minimum N,E noise [m/sqrt(s)]
cfg.insHeadingWalkDeg = 0.01;                % minimum [deg/sqrt(s)]
cfg.useInsSigmaGrowth = true;                % approximate growth from INS reports
cfg.aPosStdM = [5; 5];                      % initial common A error [m]
cfg.aHeadingStdDeg = 1;                      % initial common azimuth error [deg]
cfg.aPosWalkM = [0.02; 0.02];                % drift of A [m/sqrt(s)]
cfg.aHeadingWalkDeg = 0.002;                 % drift of A [deg/sqrt(s)]
cfg.nisLimit = 13.8155105579643;             % 2-D chi-square 99.9%, Inf disables
end
