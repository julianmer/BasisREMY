% jbss_make_mets.m  —  BasisREMY: builds jbss's spin systems with jbss's own script.
%
% Since jbss d3d6288 my_mets/my_spinSystem.mat is no longer in the repository: jbss's
% run_generate_my_mets.m writes it (its nested FID-A fork's spin systems plus GABA and Tau
% after Govind et al. 2015). This runs that script unchanged. Octave saves in its own text
% format and adds no extension where MATLAB writes a .mat file, so the MAT format is set for
% the run and the extension added afterwards.
%
% USAGE:
%   jbss_make_mets(curfolder)        % curfolder = the jbss checkout

function jbss_make_mets(curfolder)
    old = save_default_options('-mat7-binary');
    try
        run_script(fullfile(curfolder, 'run_generate_my_mets.m'));
    catch err
        save_default_options(old);
        rethrow(err);
    end
    save_default_options(old);

    names = {'my_spinSystem', 'GABA_govind', 'Tau_govind'};
    for k = 1:numel(names)
        p = fullfile(curfolder, 'my_mets', names{k});
        if isfile(p)
            movefile(p, [p '.mat'], 'f');
        end
    end
end

function run_script(path)
    % the script starts with clear: its own workspace, not jbss_make_mets's. source, not run:
    % run changes into the script's folder, and Octave 11 then drops the relative entries
    % from the load path ('./externals/...'), so later calls could not find jbss's functions
    source(path);
end
