function scale = mrscloud_basis_scale(save_dir, sequence, te, localization, vendor)
% MRSCLOUD_BASIS_SCALE  The factor MRSCloud's own basis builder divides a basis set by: the
% largest real spectrum point over every metabolite and sub-spectrum (with SUM and DIFF) of the
% .mat files sim_signals*.m saved in save_dir. As run_simulations_cloud.m builds its LCModel
% set: addMMFlag 0, editTarget from simMRS.json ('GABA').
    basis = fit_makeBasis_MRSCloud(save_dir, 0, sequence, 'GABA', te, localization, vendor);
    scale = basis.scale;
end
