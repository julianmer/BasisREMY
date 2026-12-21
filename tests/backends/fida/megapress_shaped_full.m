function [fid_re, fid_im] = megapress_shaped_full(metab, n, sw, Bfield, lw, taus, edit_path, editTp, ...
                                                 editFreq, refoc_path, refTp, thkX, thkY, ...
                                                 fovX, fovY, nX, nY, editPh)
% Reference for fida_run.m's 'megapress_shaped' kind: FID-A's sim_megapress_shaped chain run
% at every grid point, one after the other, with the coherence-order filters fida_run.m uses
% (order -1 after the excitation, inverted by a refocusing pulse, kept by an editing pulse),
% scaled by FID-A's voxRatio and referenced to 4.65 ppm as fida_run.m does. editPh [deg] is added
% to both editing pulses: the result must not depend on it. Conventional (not
% gradient-modulated) pulses only.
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
    for k = 1:length(sys); sys(k).shifts = sys(k).shifts - 3; end
    [H, d0] = sim_Hamiltonian(sys, Bfield);
    delays = [taus(1) - refTp/2, taus(2) - (refTp + editTp)/2, taus(3) - (editTp + refTp)/2, ...
              taus(4) - (refTp + editTp)/2, taus(5) - editTp/2];
    accumFid = 0;
    for ix = 1:nX
        for iy = 1:nY
            d = sim_excite(d0, H, 'x');
            d = sim_COF(H, d, -1);
            d = sim_evolve(d, H, delays(1) / 1000);
            d = sim_shapedRF(d, H, refRF, refTp, 180, 90, x(ix), Gx);
            d = sim_COF(H, d, 1);
            d = sim_evolve(d, H, delays(2) / 1000);
            d = sim_shapedRF(d, H, editRF, editTp, 180, 90 + editPh);
            d = sim_COF(H, d, 1);
            d = sim_evolve(d, H, delays(3) / 1000);
            d = sim_shapedRF(d, H, refRF, refTp, 180, 90, y(iy), Gy);
            d = sim_COF(H, d, -1);
            d = sim_evolve(d, H, delays(4) / 1000);
            d = sim_shapedRF(d, H, editRF, editTp, 180, 90 + editPh);
            d = sim_COF(H, d, -1);
            d = sim_evolve(d, H, delays(5) / 1000);
            out = sim_readout(d, H, n, sw, lw, 90);
            accumFid = accumFid + out.fids(:);
        end
    end
    accumFid = accumFid / (nX * nY);
    if fovX > thkX                      % run_simMegaPressShaped_fast.m's voxRatio
        accumFid = accumFid * (fovX * fovY) / (thkX * thkY);
    end
    t = (0:numel(accumFid)-1)' / sw;
    fid = accumFid .* exp(-1i * 2 * pi * (4.65 - 3) * Bfield * 42.577 * t);
    fid_re = real(fid); fid_im = imag(fid);
end
