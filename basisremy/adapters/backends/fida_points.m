function RF = fida_points(RF, npts, steam)
% FIDA_POINTS  The pulse as FID-A's shaped run scripts play it: rf_resample(RF, 100) right after
% loading (run_simSteamShaped*.m only when the waveform has more than 200 points). npts is the
% sheet's 'Points per Pulse'; 0 ('all') plays the waveform as given.
    if nargin < 3
        steam = false;
    end
    if npts > 0 && (~steam || size(RF.waveform, 1) > 200)
        pkg load signal;                     % rf_resample uses resample()
        RF = rf_resample(RF, npts);
    end
end
