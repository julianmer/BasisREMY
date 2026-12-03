function [fid_re, fid_im] = megapress_shaped_full(metab, n, sw, Bfield, lw, taus, edit_path, editTp, ...
                                                 editFreq, refoc_path, refTp, thkX, thkY, ...
                                                 fovX, fovY, nX, nY)
% Reference for fida_run.m's 'megapress_shaped' kind: the full nX x nY x 32 runs of
% FID-A's sim_megapress_shaped (the loop fida_run.m ran until 3 Dec 2026), referenced
% to 4.65 ppm as fida_run.m does. Conventional (not gradient-modulated) pulses only.
    S = load('metabolites/spinSystems.mat');
    sys = S.(['sys' metab]);
    gamma = 42577000;
    editRF = io_loadRFwaveform(edit_path, 'inv', 0);
    editRF = rf_freqshift(editRF, editTp, (3 - editFreq) * Bfield * gamma / 1e6);
    refRF = io_loadRFwaveform(refoc_path, 'ref', 0);
    assert(~refRF.isGM);
    Gx = (refRF.tbw / (refTp/1000)) / (gamma * thkX / 10000);
    Gy = (refRF.tbw / (refTp/1000)) / (gamma * thkY / 10000);
    x = linspace(-fovX/2, fovX/2, nX);
    y = linspace(-fovY/2, fovY/2, nY);
    editPhCyc1 = [0 90];
    editPhCyc2 = [0 90 180 270];
    refPh = [0 90];
    accumFid = 0;
    for ix = 1:nX
        for iy = 1:nY
            for EP1 = 1:2
                for EP2 = 1:4
                    for RP1 = 1:2
                        for RP2 = 1:2
                            out = sim_megapress_shaped(n, sw, Bfield, lw, taus, sys, ...
                                      editRF, editTp, editPhCyc1(EP1), editPhCyc2(EP2), ...
                                      refRF, refTp, Gx, Gy, x(ix), y(iy), ...
                                      refPh(RP1), refPh(RP2));
                            if xor(RP1 == 2, RP2 == 2); sgn = -1; else; sgn = 1; end
                            accumFid = accumFid + sgn * out.fids(:);
                        end
                    end
                end
            end
        end
    end
    accumFid = accumFid / (nX * nY * 2 * 4 * 4);
    t = (0:numel(accumFid)-1)' / sw;
    fid = accumFid .* exp(-1i * 2 * pi * (4.65 - 3) * Bfield * 42.577 * t);
    fid_re = real(fid); fid_im = imag(fid);
end
