function M = mueller_on_cone(EV, EH, ni, xi, yi, ct, st, ca, sa)
%MUELLER_ON_CONE  Bohren & Huffman Mueller matrix at points of the scattering
%                 cone around one incident direction, from Cartesian far fields.
%
%   M = mueller_on_cone(EV, EH, ni, xi, yi, ct, st, ca, sa)
%
%   EV, EH : Q x 3 complex, Cartesian far-field vectors at the Q cone points
%            for V and H incidence:
%                EV = Svv theta-hat_s + Svh phi-hat_s
%                EH = Shv theta-hat_s + Shh phi-hat_s
%            (MIDAS names are incident-then-received.)
%   ni     : 1 x 3 incident direction
%   xi, yi : 1 x 3 incident V and H unit vectors (theta-hat_i, phi-hat_i)
%   ct, st : Q x 1 cos/sin of the scattering angle Theta
%   ca, sa : Q x 1 cos/sin of the cone azimuth a
%   M      : Q x 16 row-major Mueller elements (see MUELLER_FROM_AMPL)
%
%   Cone point  n_s = ct ni + st (ca xi + sa yi).  Bohren & Huffman basis,
%   continuous at Theta = 0 and 180 (at a = 0 it is ADDA's frame):
%       e_par_i  = ca xi + sa yi        e_perp_i = sa xi - ca yi
%       e_par_s  = ct (ca xi + sa yi) - st ni   (theta-hat')
%       e_perp_s = e_perp_i                     (-phi-hat')
%   and [S2 S3; S4 S1] = [e_par_s; e_perp_s] * [E(e_par_i), E(e_perp_i)].
%
%   Used by MIDAS_MUELLER_ORIENTAVG_INTERP (interpolated EV/EH) and for the
%   exact Theta = 0 / 180 values (the forward/backward rows, repeated over a).
%
%   See also MUELLER_FROM_AMPL, FIND_FWBK_ROWS.

    u     = ca.*xi + sa.*yi;                        % in-plane unit vector
    epar  = ct.*u  - st.*ni;                        % theta-hat' of n_s
    eperp = sa.*xi - ca.*yi;                        % BH: -phi-hat'

    Epar  = ca.*EV + sa.*EH;                        % response to E_inc = e_par_i
    Eperp = sa.*EV - ca.*EH;                        % response to E_inc = e_perp_i

    S2 = sum(epar  .* Epar,  2);   S4 = sum(eperp .* Epar,  2);
    S3 = sum(epar  .* Eperp, 2);   S1 = sum(eperp .* Eperp, 2);

    M = mueller_from_ampl(S1, S2, S3, S4);
end
