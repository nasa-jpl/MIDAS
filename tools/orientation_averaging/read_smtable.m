function [th_i, ph_i, beta, th_s, ph_s, S, nrx] = read_smtable(fname)
%READ_SMTABLE  Read one MIDAS Smtable_*.dat scattering-matrix file.
%
%   [th_i, ph_i, beta, th_s, ph_s, S, nrx] = read_smtable(fname)
%
%   th_i, ph_i, beta : incident direction and polarization angle, degrees,
%                      taken from the header line
%                      "THETA = ...; PHI = ...; BETA = ...; NRX = ..."
%   nrx              : number of regular (grid) receivers, from NRX in the
%                      header.  Rows 1:nrx are the receiver grid; rows
%                      nrx+1:end are the extra forward/backward receivers
%                      MIDAS appends for every incident direction (only those
%                      not already on the grid).  Files written before NRX
%                      was added have no extra rows: nrx = number of rows.
%   th_s, ph_s       : N x 1 receiver angles, degrees (MIDAS x-polar convention)
%   S                : N x 4 complex, columns [Svv Svh Shv Shh] exactly as
%                      written by MIDAS, where the FIRST letter is the
%                      incident polarization and the SECOND the received one
%                      (Compute_Scattering_Matrices.f90: Vh = E_v . h_s).
%                      The Jones matrix is therefore
%                          [Es_V]   [Svv Shv] [Ei_V]
%                          [Es_H] = [Svh Shh] [Ei_H]
%                      i.e. [S(:,1) S(:,3); S(:,2) S(:,4)], in the
%                      target-frame (V,H) = (theta-hat, phi-hat) basis.
%
%   Unlike readSfiles this keeps the FULL receiver grid (all phi_s), which the
%   orientation average needs, and returns the incident direction from the
%   header so the caller never has to rely on file ordering.

    fid = fopen(fname, 'r');
    if fid < 0
        error('read_smtable:open', 'Cannot open %s', fname);
    end
    cleaner = onCleanup(@() fclose(fid));

    hdr  = fgetl(fid);
    nums = str2double(regexp(hdr, '[-+]?\d*\.?\d+(?:[eEdD][-+]?\d+)?', 'match'));
    if numel(nums) < 3 || any(~isfinite(nums(1:3)))
        error('read_smtable:header', ...
              'Cannot parse THETA/PHI/BETA from header of %s:\n  %s', fname, hdr);
    end
    th_i = nums(1);  ph_i = nums(2);  beta = nums(3);

    fgetl(fid);                                  % column-title line

    C = textscan(fid, '%f%f%f%f%f%f%f%f%f%f', 'CollectOutput', true);
    A = C{1};
    if isempty(A) || size(A,2) ~= 10
        error('read_smtable:data', ...
              'Expected 10 numeric columns in %s, got %d.', fname, size(A,2));
    end

    th_s = A(:,1);
    ph_s = A(:,2);
    S    = complex(A(:,[3 5 7 9]), A(:,[4 6 8 10]));

    if numel(nums) >= 4 && isfinite(nums(4))
        nrx = round(nums(4));
        if nrx < 1 || nrx > size(A,1)
            error('read_smtable:nrx', 'NRX = %d in %s but the file has %d rows.', ...
                  nrx, fname, size(A,1));
        end
    else
        nrx = size(A,1);                         % older file: grid only
    end
end
