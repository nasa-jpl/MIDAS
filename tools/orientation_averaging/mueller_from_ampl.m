function M = mueller_from_ampl(S1, S2, S3, S4)
%MUELLER_FROM_AMPL  Full 4x4 Mueller matrix from the amplitude matrix.
%
%   M = mueller_from_ampl(S1,S2,S3,S4)   with   S = [S2 S3; S4 S1]
%
%   S1..S4 : N x 1 complex, IN THE SCATTERING-PLANE BASIS (parallel, perpendicular)
%   M      : N x 16 real, column order  [S11 S12 S13 S14 S21 ... S44]  (row-major),
%            i.e. reshape(M(k,:), 4, 4).' is the 4x4 for row k.
%
%   Bohren & Huffman (1983) eq. 3.16 -- the same convention ADDA reports its
%   Mueller matrix in, and the same one phaseMatrixElements.m uses for its
%   six-element subset (a1=S11, a2=S22, a3=S33, a4=S44, b1=S12, b2=S34).
%   This routine returns all sixteen because the twelve that should vanish for
%   a randomly oriented, mirror-symmetric ensemble are a free correctness check.
%
%   See also PHASEMATRIXELEMENTS, MIDAS_MUELLER_ORIENTAVG.

    S1 = S1(:);  S2 = S2(:);  S3 = S3(:);  S4 = S4(:);

    a1 = abs(S1).^2;  a2 = abs(S2).^2;  a3 = abs(S3).^2;  a4 = abs(S4).^2;

    S23c = S2.*conj(S3);   S14c = S1.*conj(S4);   % BH: S1 S4*, not S1* S4 (S14, S24 sign)
    S24c = S2.*conj(S4);   S13c = S1.*conj(S3);
    S12c = S1.*conj(S2);   S34c = S3.*conj(S4);
    S21c = S2.*conj(S1);   S43c = S4.*conj(S3);
    S42c = S4.*conj(S2);

    M = [ ...
        0.5*(a1 + a2 + a3 + a4), ...   % S11
        0.5*(a2 - a1 + a4 - a3), ...   % S12
        real(S23c + S14c),       ...   % S13
        imag(S23c - S14c),       ...   % S14
        0.5*(a2 - a1 - a4 + a3), ...   % S21
        0.5*(a2 + a1 - a3 - a4), ...   % S22
        real(S23c - S14c),       ...   % S23
        imag(S23c + S14c),       ...   % S24
        real(S24c + S13c),       ...   % S31
        real(S24c - S13c),       ...   % S32
        real(S12c + S34c),       ...   % S33
        imag(S21c + S43c),       ...   % S34
        imag(S42c + S13c),       ...   % S41
        imag(S42c - S13c),       ...   % S42
        imag(S12c - S34c),       ...   % S43
        real(S12c - S34c)        ...   % S44
    ];
end
