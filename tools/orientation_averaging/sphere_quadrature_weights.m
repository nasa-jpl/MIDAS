function [w, info] = sphere_quadrature_weights(th, ph, type, varargin)
%SPHERE_QUADRATURE_WEIGHTS  Quadrature weights for ANY set of directions on the
%                           sphere, chosen from the MIDAS distribution type.
%
%   [w, info] = sphere_quadrature_weights(th, ph, type)
%   [w, info] = sphere_quadrature_weights(th, ph, type, 'Name', value, ...)
%
%   th, ph : N x 1 directions in degrees (MIDAS x-polar convention)
%   type   : MIDAS distribution type from IncScattDirs.dat ('lb', 'sd', 'un',
%            'gl', 'rf', ...), or '' if unknown
%   w      : N x 1 weights, sum(w) = 1  (multiply by 4*pi for steradians)
%
%   Options
%     'Method'      'auto' | 'lebedev' | 'equal' | 'product' | 'voronoi'
%                   (default 'auto': chosen from type, see below)
%     'CheckDegree' highest spherical-harmonic degree tested for the
%                   exactness diagnostic info.degree; 0 skips it  (default 60)
%     'Tol'         relative moment error accepted by that test  (default 1e-4)
%
%   Methods
%     lebedev  'lb'.  The tabulated weights of the standard Lebedev rule of the
%              same size (LEBEDEV_RULE: all 32 rules of MIDAS's
%              sphere_lebedev_rule.f90, 6 ... 5810 points), attached by
%              direction.  If the points are not that rule in MIDAS's
%              orientation, the weights are recovered from the points
%              themselves: one weight per octahedral orbit, fitted so that
%              every spherical harmonic up to the rule's degree integrates to
%              zero (accurate to ~1e-4, limited by the 4 decimals of the
%              written angles).  If that fails too, 'voronoi' with a warning.
%     equal    'sd'.  A spherical t-design is equal-weight by definition.  This
%              is also what MIDAS uses for its own qtable average of 'sd' (and
%              'rf') sets (Compute_Scattering_Quantities.f90).
%     product  'un', 'gl', 'tr', 'sm'.  Full (theta, phi) product grid: Gauss-Legendre
%              weights in cos(theta) when the theta nodes are Gauss-Legendre
%              nodes ('gl'), otherwise the trapezoid rule with the sin(theta)
%              Jacobian (SPHERE_PRODUCT_WEIGHTS); trapezoid in phi, periodic.
%     voronoi  'rf' and anything else.  Area of each point's spherical Voronoi
%              cell.  Works for any set that covers the sphere; exact only in
%              the limit of a fine set, but always positive and always summing
%              to 4*pi.  Repeated directions share their cell equally.
%
%   info.method   the method actually used
%   info.type     the type passed in
%   info.degree   highest degree L such that every spherical harmonic of
%                 degree 1..L integrates to ~0 with these weights (a measure of
%                 the rule's quality; NaN if not tested)
%   info.moment_err  relative moment error per degree 1..CheckDegree
%   info.note     why a fallback happened, if one did
%
%   See also INCIDENT_WEIGHTS, READ_INCSCATTDIRS, SPHERE_PRODUCT_WEIGHTS.

    p = inputParser;
    p.addParameter('Method',      'auto', @ischar);
    p.addParameter('CheckDegree', 60,     @(x) isscalar(x) && x >= 0);
    p.addParameter('Tol',         1e-4,   @isscalar);
    p.parse(varargin{:});
    o = p.Results;

    if nargin < 3 || isempty(type), type = ''; end
    type = lower(strtrim(type));
    th = th(:);  ph = ph(:);  N = numel(th);
    u  = [cosd(th), sind(th).*cosd(ph), sind(th).*sind(ph)];

    method = lower(o.Method);
    if strcmp(method, 'auto')
        switch type
            case 'lb',         method = 'lebedev';
            case 'sd',         method = 'equal';
            case {'un', 'gl', 'tr', 'sm'}, method = 'product';
            otherwise,         method = 'voronoi';
        end
    end

    info.type = type;  info.note = '';
    switch method
        case 'lebedev'
            [w, msg] = local_lebedev_table(u);
            if isempty(w)
                info.note = msg;
                [w, msg] = local_lebedev(u);
                if ~isempty(w)
                    method = 'lebedev-fit';
                    warning('sphere_quadrature_weights:lebedevfit', ...
                            ['%s -- Lebedev weights recovered by an orbit-wise ' ...
                             'moment fit instead (~1e-4 accurate).'], info.note);
                end
            end
            if isempty(w)
                warning('sphere_quadrature_weights:notlebedev', ...
                        '%s -- using spherical Voronoi areas instead.', msg);
                info.note = msg;  method = 'voronoi';  w = local_voronoi(u);
            end
        case 'equal'
            w = ones(N,1);
        case 'product'
            [w, msg] = local_product(th, ph, type);
            info.note = msg;
            if isempty(w)
                warning('sphere_quadrature_weights:notgrid', ...
                        '%s -- using spherical Voronoi areas instead.', msg);
                method = 'voronoi';  w = local_voronoi(u);
            end
        case 'voronoi'
            w = local_voronoi(u);
        otherwise
            error('sphere_quadrature_weights:method', ...
                  'Method must be auto, lebedev, equal, product or voronoi.');
    end
    w = w(:) / sum(w);
    info.method = method;

    if o.CheckDegree > 0
        [info.degree, info.moment_err] = local_degree(u, w, o.CheckDegree, o.Tol);
    else
        info.degree = NaN;  info.moment_err = [];
    end
end

% =========================================================================
function [w, msg] = local_lebedev_table(u)
% Tabulated Lebedev weights, attached by direction (one-to-one, within
% 0.05 deg: the written angles have 4 decimals, neighbouring points of even
% the 5810-point rule are > 2 deg apart).
    w = [];  msg = '';
    N = size(u,1);
    if ~ismember(N, lebedev_rule('sizes'))
        msg = sprintf('%d points is not a standard Lebedev rule size', N);
        return
    end
    [xyz, wL] = lebedev_rule(N);
    [c, idx]  = max(u * xyz.', [], 2);
    if min(c) < cosd(0.05) || numel(unique(idx)) ~= N
        msg = sprintf(['the %d points are not the tabulated %d-point Lebedev ' ...
                       'rule (worst mismatch %.3g deg)'], N, N, acosd(min(1, min(c))));
        return
    end
    w = wL(idx);
end

% -------------------------------------------------------------------------
function [w, msg] = local_lebedev(u)
% Orbit-wise moment fit.  Returns [] and a reason if u is not a Lebedev rule.
    w = [];  msg = '';
    N = size(u,1);
    % standard Lebedev sizes and their polynomial degree (Lebedev & Laikov 1999)
    tab = [   6   3;   14   5;   26   7;   38   9;   50  11;   74  13;
             86  15;  110  17;  146  19;  170  21;  194  23;  230  25;
            266  27;  302  29;  350  31;  434  35;  590  41;  770  47;
            974  53; 1202  59; 1454  65; 1730  71; 2030  77; 2354  83;
           2702  89; 3074  95; 3470 101; 3890 107; 4334 113; 4802 119;
           5294 125; 5810 131];
    k = find(tab(:,1) == N, 1);
    if isempty(k)
        msg = sprintf('%d points is not a standard Lebedev rule size', N);
        return
    end
    deg = tab(k,2);

    % octahedral orbits: same sorted |components| (directions are written
    % with 4 decimals, i.e. ~1e-6 accuracy, hence the 1e-4 grouping tolerance)
    [~, ~, g] = uniquetol(sort(abs(u), 2), 1e-4, 'ByRows', true, 'DataScale', 1);
    no = max(g);
    G  = sparse((1:N).', g, 1, N, no);
    sz = full(sum(G, 1));
    if any(~ismember(sz, [6 8 12 24 48]))
        msg = 'the points do not form octahedral orbits';
        return
    end

    % sum of weights = 1, and every harmonic of degree 1..deg integrates to 0.
    % Odd degrees vanish identically on inversion-symmetric orbits: skip them.
    A = sz;  b = 1;
    for l = 2:2:deg
        Y = local_ylm(l, u);
        A = [A; Y*G];               %#ok<AGROW>
        b = [b; zeros(size(Y,1),1)]; %#ok<AGROW>
    end
    if rank(A) < no
        msg = 'the Lebedev moment system is rank deficient';
        return
    end
    wo  = A \ b;
    res = norm(A*wo - b) / norm(b);
    if res > 1e-4 || any(wo <= 0)
        msg = sprintf(['the points are not exact to degree %d (moment ' ...
                       'residual %.2g)'], deg, res);
        return
    end
    w = wo(g);
end

% -------------------------------------------------------------------------
function [w, msg] = local_product(th, ph, type)
% Product-grid weights, or [] and a reason if (th,ph) is not a product grid.
    w = [];  msg = '';
    thr = round(th, 6);
    phr = mod(round(ph, 6), 360);
    tu  = unique(thr);
    if numel(tu) * numel(unique(round(ph, 6))) ~= numel(th)
        msg = sprintf('the %d directions are not a full (theta,phi) product grid', ...
                      numel(th));
        return
    end

    if strcmp(type, 'gl')
        [xg, wg] = local_gauss_legendre(numel(tu));     % ascending in cos(theta)
        [ct, o]  = sort(cosd(tu));
        if max(abs(ct - xg)) < 1e-4
            wt    = zeros(size(tu));  wt(o) = wg;        % per theta node
            [~, it] = ismember(thr, tu);
            pu    = unique(phr);
            if numel(pu) == 1
                wp = 2*pi;
            else
                gap = diff([pu; pu(1) + 360]);           % gap after each node
                wp  = (gap + circshift(gap, 1)) / 2 * pi/180;
            end
            [~, ip] = ismember(phr, pu);
            mult    = accumarray([it ip], 1);            % phi = 0 and 360 rows
            w       = wt(it) .* wp(ip) ./ mult(sub2ind(size(mult), it, ip));
            return
        end
        msg = 'theta nodes are not Gauss-Legendre nodes: trapezoid rule used';
    end
    w = sphere_product_weights(th, ph);
end

% -------------------------------------------------------------------------
function [x, w] = local_gauss_legendre(n)
% Golub-Welsch: nodes ascending in [-1,1], weights summing to 2.
    k     = (1:n-1).';
    b     = k ./ sqrt(4*k.^2 - 1);
    [V,E] = eig(diag(b,1) + diag(b,-1));
    [x,o] = sort(diag(E));
    w     = 2 * V(1,o).'.^2;
end

% -------------------------------------------------------------------------
function w = local_voronoi(u)
% Spherical Voronoi cell areas from the convex hull (= spherical Delaunay
% triangulation): the Voronoi vertices are the triangles' circumcentres.
    N = size(u,1);
    [U, ~, g] = uniquetol(u, 1e-7, 'ByRows', true, 'DataScale', 1);
    U = U ./ sqrt(sum(U.^2, 2));
    M = size(U,1);
    if M < 4
        warning('sphere_quadrature_weights:fewpoints', ...
                'Only %d distinct directions: equal weights used.', M);
        w = ones(N,1);  return
    end

    K = convhull(U(:,1), U(:,2), U(:,3));
    a = U(K(:,1),:);  b = U(K(:,2),:);  c = U(K(:,3),:);
    n = cross(b - a, c - a, 2);
    n = n ./ sqrt(sum(n.^2, 2));
    s = sign(sum(n .* a, 2));  s(s == 0) = 1;
    n = n .* s;                                    % circumcentres, outward

    nt  = size(K,1);
    inc = accumarray(K(:), repmat((1:nt).', 3, 1), [M 1], @(x) {x});
    A   = zeros(M,1);
    for v = 1:M
        if isempty(inc{v}), continue; end          % not a hull vertex
        pv = U(v,:);
        C  = n(inc{v}, :);
        t  = [1 0 0];  if abs(pv(1)) > 0.9, t = [0 1 0]; end
        e1 = cross(pv, t);  e1 = e1 / norm(e1);  e2 = cross(pv, e1);
        [~, o] = sort(atan2(C*e2.', C*e1.'));
        C  = C(o,:);  C2 = C([2:end 1], :);
        num  = abs(cross(C, C2, 2) * pv.');
        den  = 1 + C*pv.' + C2*pv.' + sum(C .* C2, 2);
        A(v) = sum(2 * atan2(num, den));           % fan of spherical triangles
    end

    if any(A <= 0)
        warning('sphere_quadrature_weights:voronoi', ...
                '%d directions got no Voronoi cell (degenerate set?).', sum(A <= 0));
    end
    if abs(sum(A) - 4*pi) > 1e-6 * 4*pi
        warning('sphere_quadrature_weights:voronoisum', ...
                ['Voronoi areas sum to %.6g, not 4*pi = %.6g: the directions ' ...
                 'may not cover the whole sphere.'], sum(A), 4*pi);
    end
    cnt = accumarray(g, 1);
    w   = A(g) ./ cnt(g);                          % duplicates share a cell
end

% -------------------------------------------------------------------------
function [deg, err] = local_degree(u, w, Lmax, tol)
% Relative moment error of each degree 1..Lmax; deg = last degree before the
% first one above tol.
    err = zeros(Lmax,1);
    for l = 1:Lmax
        Y      = local_ylm(l, u);
        rmsY   = sqrt(mean(Y.^2, 2));
        keep   = rmsY > 1e-12;
        err(l) = max(abs(Y(keep,:) * w) ./ rmsY(keep));
    end
    deg = find(err > tol, 1) - 1;
    if isempty(deg), deg = Lmax; end
end

% -------------------------------------------------------------------------
function Y = local_ylm(l, u)
% The 2l+1 real spherical harmonics of degree l (up to normalisation) at the
% unit vectors u.  Any polar axis will do: the space is rotation-invariant.
    ct = max(-1, min(1, u(:,3))).';
    pz = atan2(u(:,2), u(:,1)).';
    P  = legendre(l, ct, 'norm');                  % (l+1) x N
    m  = (1:l).';
    Y  = [P(1,:); P(2:end,:) .* cos(m*pz); P(2:end,:) .* sin(m*pz)];
end
