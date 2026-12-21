function [fid_re, fid_im, sw, hz_per_ppm, centre] = mrscloud_published(metab, vendor, te, ...
                                                                       spatial_points, save_dir)
% MRSCLOUD_PUBLISHED  One metabolite's basis function as MRSCloud's own run_simulations_cloud.m
% makes it for unedited PRESS: its simulation steps with the values of its simMRS.json (carrier,
% flip angles, the default metabolites it always adds), then its basis builder for the LCModel
% set (fit_makeBasis_MRSCloud, addMMFlag 0): DC-corrected and divided by the set's largest
% point. The FID is in MRSCloud's frame (centre [ppm]); hz_per_ppm converts ppm to Hz.
    text = fileread(fullfile('externals', 'mrscloud', 'simMRS.json'));
    if exist('jsondecode', 'builtin') || exist('jsondecode', 'file')
        cfg = jsondecode(text);
    else
        cfg = loadjson(text);
    end
    names = unique([cellstr(cfg.private.metab_default(:))', {metab}], 'stable');
    for k = 1:numel(names)
        MRS_temp = struct();
        MRS_temp.flipAngle      = cfg.private.flipAngle;
        MRS_temp.centreFreq     = cfg.private.centreFreq;
        MRS_temp.edit_flipAngle = cfg.private.edit_flipAngle;
        MRS_temp.excflipAngle   = cfg.private.excflipAngle;
        MRS_temp.nX             = spatial_points;
        MRS_temp.nY             = spatial_points;
        MRS_temp.nZ             = spatial_points;
        MRS_temp.localization   = {'PRESS'};
        MRS_temp.FieldStr       = {'3T'};
        MRS_temp.vendor         = {vendor};
        MRS_temp.seq            = {'UnEdited'};
        MRS_temp.metab          = names{k};
        MRS_temp.Nmetab         = 1;
        MRS_temp.TEs            = num2cell(te);
        MRS_temp.save_dir       = save_dir;
        MRS_opt = load_parameters(MRS_temp);
        sim_signals(MRS_opt);
    end
    basis = fit_makeBasis_MRSCloud(save_dir, 0, 'UnEdited', cfg.userInput.editTarget{1}, te, ...
                                   'PRESS', vendor);
    fid = basis.fids(:, strcmp(basis.name, metab), 1);
    fid_re = real(fid(:));
    fid_im = imag(fid(:));
    sw = MRS_opt.sw;
    hz_per_ppm = MRS_opt.Bfield * MRS_opt.gamma / 1e6;
    centre = MRS_opt.centreFreq;
end
