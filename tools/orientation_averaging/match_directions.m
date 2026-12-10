function [idx, dmax] = match_directions(th_q, ph_q, th_ref, ph_ref, tolDeg)
%MATCH_DIRECTIONS  Find each query direction in a reference direction list.
%
%   [idx, dmax] = match_directions(th_q, ph_q, th_ref, ph_ref, tolDeg)
%
%   th_q, ph_q     : Nq query directions, degrees (MIDAS x-polar)
%   th_ref, ph_ref : Nr reference directions, degrees
%   tolDeg         : max great-circle mismatch accepted, degrees (default 0.01;
%                    MIDAS writes 4 decimals in Smtable headers and
%                    IncScattDirs.dat, but only 2 in Qidtable)
%   idx            : Nq x 1, th_ref(idx) is the match of th_q
%   dmax           : worst great-circle mismatch, degrees
%
%   Matching is by direction (dot product), so equivalent spellings of the
%   same direction (phi = 0 vs 360, any phi at a pole) match.  When several
%   reference entries are the SAME direction -- e.g. the pole rows of a
%   uniform (theta,phi) grid, one per phi -- the tie is broken by the written
%   angles, and every query must get a DISTINCT reference entry.  Anything
%   else is an error: a wrong weight attached to a direction would bias the
%   orientation average silently.

    if nargin < 5 || isempty(tolDeg), tolDeg = 0.01; end

    uq = local_u(th_q, ph_q);
    ur = local_u(th_ref, ph_ref);
    nq = size(uq,1);
    ctol = cosd(tolDeg);

    idx   = zeros(nq,1);
    dang  = zeros(nq,1);
    taken = false(size(ur,1),1);
    chunk = 512;
    for k0 = 1:chunk:nq
        kk = k0 : min(k0+chunk-1, nq);
        C  = ur * uq(kk,:).';                       % Nr x numel(kk)
        for j = 1:numel(kk)
            q    = kk(j);
            cand = find(C(:,j) >= ctol);
            if isempty(cand)
                [cm, ~] = max(C(:,j));
                error('match_directions:nomatch', ...
                      ['Direction (%.4f, %.4f) has no match within %.3g deg ' ...
                       '(closest %.3g deg).'], th_q(q), ph_q(q), tolDeg, ...
                      acosd(max(-1, min(1, cm))));
            end
            if numel(cand) > 1                       % same direction listed twice
                % compare the written angles WITHOUT wrapping phi, so that the
                % phi = 0 and phi = 360 rows of a grid each find their own twin
                dth = abs(th_ref(cand) - th_q(q));
                dph = abs(ph_ref(cand) - ph_q(q));
                [~, o] = sort(dth + dph);
                cand = cand(o);
            end
            free = cand(~taken(cand));
            if isempty(free)
                error('match_directions:notbijective', ...
                      ['Direction (%.4f, %.4f) matches only reference entries ' ...
                       'already used by other queries (duplicated files?).'], ...
                      th_q(q), ph_q(q));
            end
            idx(q)        = free(1);
            taken(free(1)) = true;
            dang(q)       = acosd(max(-1, min(1, C(free(1), j))));
        end
    end
    dmax = max([dang; 0]);
end

% -------------------------------------------------------------------------
function u = local_u(th, ph)
    th = th(:);  ph = ph(:);
    u  = [cosd(th), sind(th).*cosd(ph), sind(th).*sind(ph)];
end
