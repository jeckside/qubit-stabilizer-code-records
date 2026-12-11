// ==========================================================================
// Master Magma Verification: All 10 Primitive Qubit World Records
// Author: Eugene Volokitin (volokitineugene@gmail.com), SUAI, Saint Petersburg
// ==========================================================================
F<w> := GF(4); // w^2 + w + 1 = 0
P<x> := PolynomialRing(F);

procedure VerifyHermQC(m, lam_val, p, k0, h, g, f_polys, expected_d, live_lb, live_ub)
    n := p * m;
    assert h * g eq x^m - lam_val;
    gens := [ (g * fp) mod (x^m - lam_val) : fp in f_polys ];
    rows := [];
    for sh in [0..k0-1] do
        row := [];
        for blk in gens do
            shifted := (x^sh * blk) mod (x^m - lam_val);
            row cat:= [ Coefficient(shifted, j) : j in [0..m-1] ];
        end for;
        Append(~rows, row);
    end for;
    C := LinearCode<F, n | rows>;
    assert Dimension(C) eq k0;
    Gmat := GeneratorMatrix(C);
    C_conj := LinearCode<F, n | [ [ Gmat[i,j]^2 : j in [1..n] ] : i in [1..k0] ]>;
    C_hdual := Dual(C_conj);
    assert C subset C_hdual;
    W := WeightDistribution(C);
    WD := DualWeightDistribution(C);
    Wmap := AssociativeArray();
    for pair in W do Wmap[pair[1]] := pair[2]; end for;
    dQ := Min([ pair[1] : pair in WD | pair[1] ge 1 and pair[2] gt (IsDefined(Wmap, pair[1]) select Wmap[pair[1]] else 0) ]);
    assert dQ eq expected_d;
    printf "PASS: [[%o, %o, %o]]_2 (m=%o, p=%o, k0=%o, live=[%o,%o])\n", n, n - 2*k0, dQ, m, p, k0, live_lb, live_ub;
end procedure;

// [[69, 47, 6]]_2 (live=[5, 7])
VerifyHermQC(
    23, 1, 3, 11,
    x^11 + x^9 + x^7 + x^6 + x^5 + x + 1,
    x^12 + x^10 + x^7 + x^4 + x^3 + x^2 + x + 1,
    [
        1,
        x^8 + x^5 + w*x^4 + w*x^3 + 1,
        x^9 + w*x^7 + w^2*x^3 + w*x^2 + w^2*x + 1
    ],
    6, 5, 7
);

// [[140, 118, 5]]_2 (live=[4, 6])
VerifyHermQC(
    35, 1, 4, 11,
    x^11 + x^10 + w*x^8 + w*x^6 + w*x^4 + w*x^3 + x^2 + w*x + 1,
    x^24 + x^23 + x^22 + w^2*x^21 + x^20 + x^19 + w*x^18 + w^2*x^16 + w^2*x^15 + x^14 + w*x^13 + w^2*x^12 + x^10 + w*x^9 + w^2*x^8 + w*x^7 + w*x^6 + w*x^4 + w^2*x^3 + w*x^2 + w*x + 1,
    [
        1,
        x^8 + w^2*x^7 + x^5 + w*x^4 + w*x^3 + w*x + w,
        x^9 + w^2*x^6 + w^2*x^4 + w*x^3 + x^2 + w^2*x + w,
        x^8 + x^7 + x^6 + w*x^5 + w^2*x^3 + w^2
    ],
    5, 4, 6
);

// [[155, 135, 5]]_2 (live=[4, 6])
VerifyHermQC(
    31, 1, 5, 10,
    x^10 + x^9 + x^6 + x^5 + x^4 + x^2 + 1,
    x^21 + x^20 + x^19 + x^18 + x^15 + x^13 + x^12 + x^10 + x^8 + x^5 + x^2 + 1,
    [
        1,
        x^6 + w^2*x^5 + w*x^4 + w^2*x^3 + x^2 + x + w^2,
        x^5 + w^2*x^4 + w*x^3 + w^2*x + w^2,
        x^6 + w*x^5 + w^2*x^3 + w^2*x^2 + w,
        x^7 + w*x^5 + w^2*x^4 + x^2 + x + 1
    ],
    5, 4, 6
);

// [[161, 139, 5]]_2 (live=[4, 6])
VerifyHermQC(
    23, 1, 7, 11,
    x^11 + x^9 + x^7 + x^6 + x^5 + x + 1,
    x^12 + x^10 + x^7 + x^4 + x^3 + x^2 + x + 1,
    [
        1,
        x^8 + x^7 + x^6 + w*x^4 + w^2*x^3 + w^2*x^2 + w^2*x + w^2,
        x^9 + x^8 + w*x^7 + w^2*x^6 + x^5 + w^2*x^4 + w^2*x^3 + x^2 + w*x + 1,
        x^7 + x^6 + w*x^4 + x^2 + x + w^2,
        x^8 + w*x^7 + x^6 + w^2*x^5 + x^4 + w^2*x^3 + w^2*x^2 + x + w,
        x^8 + w^2*x^7 + w^2*x^6 + x^4 + w^2*x^3 + w*x^2 + w^2*x + 1,
        x^8 + x^7 + x^5 + w^2*x^4 + w^2*x^3 + w^2*x^2 + w
    ],
    5, 4, 6
);

// [[164, 144, 5]]_2 (live=[4, 6])
VerifyHermQC(
    41, 1, 4, 10,
    x^10 + w^2*x^8 + w*x^7 + x^5 + w*x^3 + w^2*x^2 + 1,
    x^31 + w^2*x^29 + w*x^28 + w*x^27 + x^26 + w*x^25 + x^24 + w*x^23 + w^2*x^22 + w*x^21 + x^20 + x^19 + w^2*x^17 + x^16 + x^15 + w^2*x^14 + x^12 + x^11 + w*x^10 + w^2*x^9 + w*x^8 + x^7 + w*x^6 + x^5 + w*x^4 + w*x^3 + w^2*x^2 + 1,
    [
        1,
        x^6 + w^2*x^4 + w*x^3 + w*x^2 + 1,
        x^7 + w*x^6 + w^2*x^5 + x^4 + x^3 + w*x^2 + w*x + w,
        x^7 + x^5 + w*x^3 + x + w
    ],
    5, 4, 6
);

// [[175, 153, 5]]_2 (live=[4, 6])
VerifyHermQC(
    35, 1, 5, 11,
    x^11 + x^10 + w*x^8 + w*x^6 + w*x^4 + w*x^3 + x^2 + w*x + 1,
    x^24 + x^23 + x^22 + w^2*x^21 + x^20 + x^19 + w*x^18 + w^2*x^16 + w^2*x^15 + x^14 + w*x^13 + w^2*x^12 + x^10 + w*x^9 + w^2*x^8 + w*x^7 + w*x^6 + w*x^4 + w^2*x^3 + w*x^2 + w*x + 1,
    [
        1,
        x^8 + w^2*x^7 + w^2*x^5 + w*x^4 + w^2*x^2 + w^2,
        x^7 + x^6 + x^5 + x^3 + w*x^2 + w*x + w^2,
        x^8 + w^2*x^7 + x^6 + w^2*x^4 + w^2*x^3 + w*x^2 + 1,
        x^6 + x^5 + x^4 + w*x^3 + w*x + 1
    ],
    5, 4, 6
);

// [[184, 162, 5]]_2 (live=[4, 6])
VerifyHermQC(
    23, 1, 8, 11,
    x^11 + x^9 + x^7 + x^6 + x^5 + x + 1,
    x^12 + x^10 + x^7 + x^4 + x^3 + x^2 + x + 1,
    [
        1,
        x^8 + x^7 + w*x^6 + w*x^5 + x^4 + x^2 + w^2*x + 1,
        x^9 + w^2*x^8 + w*x^7 + x^6 + w*x^4 + w*x^2 + w^2*x + w,
        x^8 + w*x^7 + x^6 + x^5 + w*x^4 + w^2*x^3 + w^2*x^2 + w*x + w^2,
        x^8 + x^7 + w*x^6 + w^2*x^5 + w^2*x^3 + w^2*x^2 + x + w,
        x^8 + w*x^7 + w*x^6 + w*x^5 + w^2*x^4 + w,
        x^6 + w*x^5 + w*x^4 + x^2 + x + w^2,
        x^8 + w*x^6 + w*x^5 + x^4 + w^2*x^3 + w*x^2 + x + w
    ],
    5, 4, 6
);

// [[207, 185, 5]]_2 (live=[4, 6])
VerifyHermQC(
    23, 1, 9, 11,
    x^11 + x^9 + x^7 + x^6 + x^5 + x + 1,
    x^12 + x^10 + x^7 + x^4 + x^3 + x^2 + x + 1,
    [
        1,
        x^8 + x^7 + w*x^5 + x^4 + w*x^3 + x^2 + 1,
        x^9 + w^2*x^8 + w*x^6 + w*x^5 + x^4 + w^2*x^3 + w^2*x^2 + w^2*x + 1,
        x^8 + x^7 + w^2*x^6 + w^2*x^5 + x^4 + x^2 + w*x + w^2,
        x^5 + w^2*x^4 + w*x^2 + x + w,
        x^9 + w*x^7 + w*x^6 + w*x^5 + x^4 + w*x^3 + w*x^2 + w^2,
        x^9 + x^8 + w*x^7 + w*x^6 + w^2*x^4 + w^2*x^2 + w^2*x + 1,
        x^7 + w*x^5 + x^3 + w*x^2 + w^2*x + w,
        x^8 + x^7 + w^2*x^6 + x^5 + w*x^4 + w*x^3 + w^2
    ],
    5, 4, 6
);

// [[210, 188, 5]]_2 (live=[4, 6])
VerifyHermQC(
    35, 1, 6, 11,
    x^11 + x^10 + w*x^8 + w*x^6 + w*x^4 + w*x^3 + x^2 + w*x + 1,
    x^24 + x^23 + x^22 + w^2*x^21 + x^20 + x^19 + w*x^18 + w^2*x^16 + w^2*x^15 + x^14 + w*x^13 + w^2*x^12 + x^10 + w*x^9 + w^2*x^8 + w*x^7 + w*x^6 + w*x^4 + w^2*x^3 + w*x^2 + w*x + 1,
    [
        1,
        x^8 + w^2*x^6 + w*x^4 + x^2 + w*x + w,
        x^6 + x^4 + w^2*x^3 + x^2 + x + 1,
        x^8 + w^2*x^6 + x^5 + w*x^4 + w*x^2 + w^2*x + w^2,
        x^7 + w^2*x^6 + x^5 + x + w,
        x^9 + w^2*x^6 + w^2*x^5 + w^2*x^4 + w^2*x^2 + x + w
    ],
    5, 4, 6
);

// [[252, 228, 5]]_2 (live=[4, 6])
VerifyHermQC(
    63, 1, 4, 12,
    x^12 + w^2*x^11 + w*x^10 + x^9 + x^8 + x^6 + w^2*x^5 + w*x^4 + w^2*x^2 + 1,
    x^51 + w^2*x^50 + w*x^47 + w*x^46 + w^2*x^45 + w^2*x^44 + w^2*x^43 + w^2*x^42 + w*x^41 + x^40 + w*x^38 + w^2*x^37 + x^36 + x^35 + x^34 + w*x^33 + w*x^32 + w*x^31 + x^30 + x^29 + x^28 + w^2*x^27 + x^25 + x^22 + w^2*x^21 + x^20 + w*x^19 + w^2*x^16 + w*x^13 + w*x^12 + w^2*x^11 + w*x^10 + w*x^8 + w^2*x^5 + w^2*x^2 + 1,
    [
        1,
        x^8 + w^2*x^6 + w^2*x^5 + x^4 + w^2*x^3 + w*x^2 + w,
        x^7 + x^6 + w*x^5 + w*x^4 + w^2*x^3 + w^2*x^2 + w,
        x^9 + w*x^8 + w*x^7 + x^6 + w*x^5 + w*x^4 + x^3 + w*x^2 + w*x + 1
    ],
    5, 4, 6
);

printf "ALL 10 PRIMITIVE QUBIT WORLD RECORDS VERIFIED!\n";
