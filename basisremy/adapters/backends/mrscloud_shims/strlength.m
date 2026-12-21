function n = strlength(s)
% MATLAB's strlength for Octave, which lacks it: MRSCloud's fit_makeBasis_MRSCloud.m names its
% saved basis with it. Characters per string (char row, or each cell of a cell array).
    if ischar(s)
        n = size(s, 2);
    else
        n = cellfun(@numel, s);
    end
end
