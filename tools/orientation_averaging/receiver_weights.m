function [w, kind] = receiver_weights(th, ph, mode, sca)
%RECEIVER_WEIGHTS  Solid-angle weights for a MIDAS receiver set.
%
%   [w, kind] = receiver_weights(th, ph)
%   [w, kind] = receiver_weights(th, ph, mode)
%   [w, kind] = receiver_weights(th, ph, mode, sca)
%
%   th, ph : N x 1 receiver angles in degrees (MIDAS x-polar convention)
%   mode   : 'auto' (default) | 'grid' | 'lebedev' | 'equal' | 'product' |
%            'voronoi'
%   sca    : optional, the SCATTERING DIRECTIONS section of IncScattDirs.dat
%            (READ_INCSCATTDIRS(...).sca).  When it lists exactly these
%            receivers, its 'Dist Type' selects the rule in 'auto' mode.
%   w      : N x 1 weights in steradians, sum ~ 4*pi
%   kind   : the rule used: 'grid' (trapezoid product grid), 'lebedev',
%            'equal', 'product' (Gauss-Legendre grid) or 'voronoi'
%
%   'auto' without sca (or when sca does not match): a (theta,phi) product
%   grid gets the trapezoid rule, a standard Lebedev size gets Lebedev
%   weights, anything else gets spherical Voronoi areas.
%
%   Why the receiver rule matters at the ENDPOINTS: a product grid puts nodes
%   at theta_s = 0 and 180 where sin(theta_s) = 0, so those receivers carry
%   ZERO weight.  For a transmitter pointing along +x, its own forward and
%   backward directions are exactly those zero-weight nodes -- so the binned
%   Theta = 0 and Theta = 180 values lose precisely the contributions that
%   should dominate them.  (The exact forward/backward rows, FWBK_EXACT, fix
%   this.)
%
%   See also SPHERE_QUADRATURE_WEIGHTS, SPHERE_PRODUCT_WEIGHTS, READ_INCSCATTDIRS.

    if nargin < 3 || isempty(mode), mode = 'auto'; end
    if nargin < 4, sca = []; end

    th = th(:);  ph = ph(:);
    N  = numel(th);
    nt = numel(unique(round(th,9)));
    np = numel(unique(round(ph,9)));
    isgrid = nt*np == N;

    mode = lower(mode);
    if strcmp(mode, 'auto')
        type = local_type(sca, th, ph);
        if strcmp(type, 'un') || (isempty(type) && isgrid)
            mode = 'grid';
        elseif ~isempty(type)
            [w, info] = sphere_quadrature_weights(th, ph, type, 'CheckDegree', 0);
            w = 4*pi * w;  kind = info.method;  return
        elseif ismember(N, lebedev_rule('sizes'))
            mode = 'lebedev';
        else
            mode = 'voronoi';
        end
    end

    switch mode
        case 'grid'
            w = sphere_product_weights(th, ph);  kind = 'grid';
        case {'lebedev', 'equal', 'product', 'voronoi'}
            [w, info] = sphere_quadrature_weights(th, ph, '', 'Method', mode, ...
                                                  'CheckDegree', 0);
            w = 4*pi * w;  kind = info.method;
        otherwise
            error('receiver_weights:mode', ...
                  'mode must be auto, grid, lebedev, equal, product or voronoi.');
    end
end

% -------------------------------------------------------------------------
function type = local_type(sca, th, ph)
% The receiver Dist Type from IncScattDirs.dat, only if the file lists exactly
% these receivers (the Smtable grid rows).
    type = '';
    if isempty(sca), return; end
    if sca.N ~= numel(th)
        warning('receiver_weights:count', ...
                ['IncScattDirs.dat lists %d scattering directions but the ' ...
                 'Smtable grid has %d rows: its Dist Type is ignored.'], ...
                sca.N, numel(th));
        return
    end
    u1 = [cosd(th), sind(th).*cosd(ph), sind(th).*sind(ph)];
    u2 = [cosd(sca.th), sind(sca.th).*cosd(sca.ph), sind(sca.th).*sind(sca.ph)];
    if max(acosd(min(1, sum(u1 .* u2, 2)))) > 0.01
        warning('receiver_weights:order', ...
                ['IncScattDirs.dat scattering directions differ from the ' ...
                 'Smtable grid rows: its Dist Type is ignored.']);
        return
    end
    type = sca.type;
end
