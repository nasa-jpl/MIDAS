function F = fwbk_exact(th_i, ph_i, th_s, ph_s, S, nA, tolDeg)
%FWBK_EXACT  Exact forward (Theta = 0) and backward (Theta = 180) Mueller
%            matrices of ONE incident direction, from its own receiver rows.
%
%   F = fwbk_exact(th_i, ph_i, th_s, ph_s, S)
%   F = fwbk_exact(th_i, ph_i, th_s, ph_s, S, nA, tolDeg)
%
%   th_i, ph_i : incident direction, degrees (MIDAS x-polar)
%   th_s, ph_s : ALL receiver rows of the Smtable file (grid + extras), degrees
%   S          : matching N x 4 complex, columns [Svv Svh Shv Shh] as written
%   nA         : azimuth samples for the average about the beam (default 72)
%   tolDeg     : max direction mismatch to accept a row, degrees (default 0.01)
%
%   F.idx_f, F.idx_b     row indices used (forward / backward)
%   F.found_f, F.found_b true if a row lies within tolDeg of that direction
%   F.Mf, F.Mb           1 x 16 row-major Mueller, averaged over the azimuth a
%                        of the (undefined) scattering plane, NaN if not found
%   F.Sco_f              forward co-polarized sum  V_i.E_V + H_i.E_H  (complex),
%                        independent of the receiver basis; the optical theorem
%                        makes Im(F.Sco_f) proportional to C_ext
%
%   MIDAS (Compute_Scattering_Matrices / Write_txt_Sfiles) appends, after the
%   NRX grid rows, a forward and a backward receiver for every incident
%   direction that is not already on the grid.  The row is searched among ALL
%   rows, so a direction that coincides with a grid node is found there.
%
%   At Theta = 0 and 180 the scattering plane is undefined; the orientation
%   average includes a rotation about the beam, so the Mueller matrix is
%   averaged over the plane azimuth a, with the same Bohren & Huffman basis as
%   MIDAS_MUELLER_ORIENTAVG_INTERP (via MUELLER_ON_CONE).  The far field is
%   rebuilt as a Cartesian vector from the row's OWN theta-hat_s / phi-hat_s,
%   so the receiver basis at the found row (pole node, backward direction
%   where phi-hat flips) is handled automatically.
%
%   See also MUELLER_ON_CONE, READ_SMTABLE.

    if nargin < 6 || isempty(nA),     nA = 72;       end
    if nargin < 7 || isempty(tolDeg), tolDeg = 0.01; end

    ni = [cosd(th_i),  sind(th_i)*cosd(ph_i), sind(th_i)*sind(ph_i)];
    xi = [-sind(th_i), cosd(th_i)*cosd(ph_i), cosd(th_i)*sind(ph_i)];    % V_i
    yi = [0,           -sind(ph_i),           cosd(ph_i)];               % H_i

    ns = [cosd(th_s), sind(th_s).*cosd(ph_s), sind(th_s).*sind(ph_s)];
    c  = ns * ni.';
    [cf, F.idx_f] = max(c);
    [cb, F.idx_b] = min(c);
    F.found_f =  cf >= cosd(tolDeg);
    F.found_b = -cb >= cosd(tolDeg);

    a  = (0:nA-1).' * (2*pi/nA);
    ca = cos(a);  sa = sin(a);  o = ones(nA,1);

    F.Mf = nan(1,16);  F.Mb = nan(1,16);  F.Sco_f = NaN;

    if F.found_f
        k = F.idx_f;
        [EV, EH] = local_E(th_s(k), ph_s(k), S(k,:));
        F.Mf    = mean(mueller_on_cone(o*EV, o*EH, ni, xi, yi,  o, 0*o, ca, sa), 1);
        F.Sco_f = xi*EV.' + yi*EH.';
    end
    if F.found_b
        k = F.idx_b;
        [EV, EH] = local_E(th_s(k), ph_s(k), S(k,:));
        F.Mb = mean(mueller_on_cone(o*EV, o*EH, ni, xi, yi, -o, 0*o, ca, sa), 1);
    end
end

% -------------------------------------------------------------------------
function [EV, EH] = local_E(t, p, s)
% Cartesian far-field vectors (1 x 3) of one receiver row.
    tS = [-sind(t), cosd(t)*cosd(p), cosd(t)*sind(p)];
    pS = [0,        -sind(p),        cosd(p)];
    EV = s(1)*tS + s(2)*pS;                          % V in: Svv, Svh
    EH = s(3)*tS + s(4)*pS;                          % H in: Shv, Shh
end
