function D = read_incscattdirs(f)
%READ_INCSCATTDIRS  Read a MIDAS IncScattDirs.dat file: the incident and the
%                   scattering (receiver) direction sets of a run.
%
%   D = read_incscattdirs(f)
%
%   f : the file, or the simulation folder that contains it (the same folder
%       as S_files\ and Q_files\).
%
%   D.file
%   D.inc, D.sca : one struct per section, with
%       .N       number of directions (Ninc / Nscat line)
%       .type    distribution type, lower case: 'lb' (Lebedev), 'sd'
%                (spherical t-design), 'un' (uniform theta/phi grid), 'gl'
%                (Gauss-Legendre grid), 'rf' (read from file), ...
%       .label   the full "Dist Type = ..." text, e.g. 'sd (W. St-d)'
%       .Ntheta, .Nphi   grid sizes when the file gives them, else NaN
%       .th, .ph N x 1 angles in degrees, MIDAS x-polar convention, in the
%                order MIDAS lists them (= transmitter / receiver order)
%   D.sca is [] if the file has no SCATTERING DIRECTIONS section.
%
%   Written by MIDAS in Main_Scattering.f90:
%       INCIDENT DIRECTIONS :
%       Ninc  974
%       Dist Type = lb
%       [Ntheta = ..; Nphi = ..]          (un, gl, rf only)
%           theta      phi
%          0.0000   0.0000
%          ...
%       SCATTERING DIRECTIONS :
%       Nscat 6697
%       ...
%
%   See also INCIDENT_WEIGHTS, SPHERE_QUADRATURE_WEIGHTS.

    if isfolder(f)
        f = fullfile(f, 'IncScattDirs.dat');
    end
    if ~isfile(f)
        error('read_incscattdirs:nofile', 'Cannot find %s', f);
    end

    txt = splitlines(fileread(f));
    tt  = strtrim(txt);

    D.file = f;
    D.inc  = local_section(tt, 'INCIDENT DIRECTIONS', f);
    if isempty(D.inc)
        error('read_incscattdirs:noinc', 'No INCIDENT DIRECTIONS section in %s', f);
    end
    D.sca  = local_section(tt, 'SCATTERING DIRECTIONS', f);
end

% -------------------------------------------------------------------------
function S = local_section(tt, key, f)
    S  = [];
    i0 = find(startsWith(tt, key), 1);
    if isempty(i0), return; end

    % header lines: count, Dist Type, optional grid sizes, then "theta phi"
    S.N = NaN;  S.type = '';  S.label = '';  S.Ntheta = NaN;  S.Nphi = NaN;
    ih  = [];
    for k = i0+1 : min(i0+6, numel(tt))
        L = tt{k};
        if startsWith(L, 'Ninc') || startsWith(L, 'Nscat')
            S.N = str2double(regexp(L, '\d+', 'match', 'once'));
        elseif startsWith(L, 'Dist Type')
            S.label = strtrim(extractAfter(L, '='));
            S.type  = lower(regexp(S.label, '^\w+', 'match', 'once'));
        elseif startsWith(L, 'Ntheta')
            v = str2double(regexp(L, '\d+', 'match'));
            S.Ntheta = v(1);  S.Nphi = v(2);
        elseif contains(L, 'theta') && contains(L, 'phi')
            ih = k;  break
        end
    end
    if isempty(ih) || ~isfinite(S.N)
        error('read_incscattdirs:header', 'Cannot parse the "%s" header of %s', key, f);
    end

    rows = tt(ih+1 : min(ih+S.N, numel(tt)));
    v    = sscanf(strjoin(rows.', ' '), '%f');
    if numel(v) ~= 2*S.N
        error('read_incscattdirs:count', ...
              '%s: expected %d (theta,phi) rows after "%s", parsed %d values.', ...
              f, S.N, key, numel(v));
    end
    v    = reshape(v, 2, S.N).';
    S.th = v(:,1);
    S.ph = v(:,2);
end
