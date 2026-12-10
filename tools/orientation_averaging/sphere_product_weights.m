function w = sphere_product_weights(th, ph)
%SPHERE_PRODUCT_WEIGHTS  Solid-angle quadrature weights for a (theta,phi) product grid.
%
%   w = sphere_product_weights(th, ph)
%
%   th, ph : N x 1 receiver angles in degrees, forming a full product grid in
%            any row order (MIDAS writes theta fastest, but that is not assumed).
%   w      : N x 1 weights in steradians; sum(w) ~ 4*pi.
%
%   Trapezoidal in both variables, with the sin(theta) Jacobian:
%
%     w = sin(theta) * dtheta_eff * dphi_eff
%
%   Two details that matter and are easy to get wrong:
%
%     - phi = 0 and phi = 360 are the SAME direction, and MIDAS writes both.
%       The trapezoid rule already gives each a half interval, so together they
%       contribute exactly one -- no extra correction, and applying one anyway
%       puts a 1.4% hole in the phi = 0 meridian.
%     - theta = 0 and 180 are each repeated once per phi.  sin(theta) = 0 kills
%       them automatically, so the pole multiplicity is harmless -- but only
%       because the Jacobian is applied.  Dropping it would weight the poles
%       37 times too heavily.
%
%   Non-uniform spacing is handled (per-node trapezoid half-intervals), so this
%   also works for a refined grid.

    th = th(:);  ph = ph(:);

    tu = unique(round(th, 9));
    pu = unique(round(ph, 9));
    if numel(tu)*numel(pu) ~= numel(th)
        error('sphere_product_weights:notgrid', ...
              ['(theta,phi) is not a full product grid: %d unique theta x %d ' ...
               'unique phi = %d, but %d rows were given.'], ...
              numel(tu), numel(pu), numel(tu)*numel(pu), numel(th));
    end

    wt = local_trapz(tu) * pi/180;                      % radians
    wp = local_trapz(pu) * pi/180;

    % phi = 0 and phi = 360 are the same meridian, and MIDAS writes both.  The
    % trapezoid rule ALREADY handles that correctly: it gives each endpoint a
    % half interval, so the pair together contributes one full interval.  Do
    % not halve them again -- that was a 1.4% deficit in sum(w_s), concentrated
    % on one meridian, which biases any incidence whose forward lobe sits near
    % phi_s = 0.
    if abs((pu(end) - pu(1)) - 360) > 1e-6 && numel(pu) > 1
        warning('sphere_product_weights:phispan', ...
                ['phi spans %g deg, not a full turn -- weights assume an open ' ...
                 'interval and will not sum to 4*pi.'], pu(end) - pu(1));
    end

    [~, it] = ismember(round(th,9), tu);
    [~, ip] = ismember(round(ph,9), pu);

    w = sind(th) .* wt(it) .* wp(ip);
end

% -------------------------------------------------------------------------
function h = local_trapz(x)
% Per-node trapezoid interval length for a sorted node list.
    x = x(:);
    n = numel(x);
    if n == 1
        h = 1;  return
    end
    d = diff(x);
    h        = zeros(n,1);
    h(1)     = d(1)/2;
    h(end)   = d(end)/2;
    h(2:n-1) = (d(1:end-1) + d(2:end))/2;
end
