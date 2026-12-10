function [w_i, info] = incident_weights(D, thi, phi_, varargin)
%INCIDENT_WEIGHTS  Orientation-average weights of the incident directions of a
%                  MIDAS run, for ANY incident set listed in IncScattDirs.dat.
%
%   [w_i, info] = incident_weights(D, thi, phi_)
%   [w_i, info] = incident_weights(D, thi, phi_, 'Name', value, ...)
%
%   D          : READ_INCSCATTDIRS output (or the file / simulation folder)
%   thi, phi_  : the incident directions actually being averaged, degrees,
%                one per Smtable file (from the file headers), in any order
%   w_i        : weights aligned with thi, renormalised to sum(w_i) = 1
%
%   Options
%     'IncWeights'  'auto' | 'lebedev' | 'equal' | 'product' | 'voronoi', or
%                   a numeric vector of weights for the FULL incident list in
%                   IncScattDirs.dat order                    (default 'auto')
%     'Tol'         direction matching tolerance, degrees     (default 0.01)
%
%   The weights are computed once for the whole incident set listed in the
%   file (SPHERE_QUADRATURE_WEIGHTS, method chosen from its 'Dist Type'), then
%   attached to each requested direction by MATCH_DIRECTIONS.  A subset (e.g.
%   the half-sample convergence test) keeps each direction's own weight,
%   renormalised.
%
%   info.method, .degree, .note   from SPHERE_QUADRATURE_WEIGHTS
%   info.type, .label, .Ninc      the incident set as described in the file
%   info.th, .ph                  the full incident list (file order)
%   info.w_all                    weights of the full list, sum 1
%   info.idx                      w_i = w_all(idx) / sum(w_all(idx))
%   info.dmatch                   worst direction mismatch, degrees
%   info.complete                 true if every listed direction is present
%   info.fortran_rule             the rule MIDAS itself uses for qtable
%                                 ('product', 'equal' or 'lebedev')
%
%   See also READ_INCSCATTDIRS, SPHERE_QUADRATURE_WEIGHTS, MATCH_DIRECTIONS.

    p = inputParser;
    p.addParameter('IncWeights', 'auto', @(x) ischar(x) || isnumeric(x));
    p.addParameter('Tol',        0.01,   @isscalar);
    p.parse(varargin{:});
    o = p.Results;

    if ~isstruct(D), D = read_incscattdirs(D); end
    I = D.inc;

    if isnumeric(o.IncWeights)
        w_all = o.IncWeights(:);
        if numel(w_all) ~= I.N
            error('incident_weights:size', ...
                  'IncWeights has %d entries but %s lists %d incident directions.', ...
                  numel(w_all), D.file, I.N);
        end
        w_all = w_all / sum(w_all);
        q = struct('method', 'user', 'degree', NaN, 'note', '');
    else
        [w_all, q] = sphere_quadrature_weights(I.th, I.ph, I.type, ...
                                               'Method', o.IncWeights);
    end

    [idx, dmax] = match_directions(thi, phi_, I.th, I.ph, o.Tol);
    w_i = w_all(idx);
    w_i = w_i / sum(w_i);

    info.method   = q.method;
    info.degree   = q.degree;
    info.note     = q.note;
    info.type     = I.type;
    info.label    = I.label;
    info.Ninc     = I.N;
    info.th       = I.th;
    info.ph       = I.ph;
    info.w_all    = w_all;
    info.idx      = idx;
    info.dmatch   = dmax;
    info.complete = numel(idx) == I.N;
    info.file     = D.file;

    % what MIDAS's own qtable average uses: grid types go to
    % Compute_Scattering_Quantities_1 (quadrature over the theta/phi grid),
    % the others to _2 (equal weights for sd/rf, Lebedev weights for lb)
    switch I.type
        case {'un', 'gl', 'tr', 'sm'}, info.fortran_rule = 'product';
        case {'sd', 'rf'},             info.fortran_rule = 'equal';
        otherwise,                     info.fortran_rule = 'lebedev';
    end
end
