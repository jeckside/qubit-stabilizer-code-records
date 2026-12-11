// ==========================================================================
// Magma Verification Script: Primitive [[207, 185, 5]]_2 Qubit Stabilizer Code
// Role: PRIMARY MUTUALLY INDEPENDENT | Live codetables.de/QECC (Dec 2026): [4, 6] -> 5
// Author: Eugene Volokitin (volokitineugene@gmail.com), SUAI, Saint Petersburg
// Construction: 1-generator Hermitian self-orthogonal quasi-cyclic [207, 11]_4 code
//               m = 23, p = 9, lambda = 1, k0 = 11, r = 22
// ==========================================================================
F<w> := GF(4); // w^2 + w + 1 = 0
P<x> := PolynomialRing(F);

m := 23; p := 9; k0 := 11; n := 207;
h := x^11 + x^9 + x^7 + x^6 + x^5 + x + 1;
g := x^12 + x^10 + x^7 + x^4 + x^3 + x^2 + x + 1;
assert h * g eq x^m - 1;
f_polys := [
    1,
    x^8 + x^7 + w*x^5 + x^4 + w*x^3 + x^2 + 1,
    x^9 + w^2*x^8 + w*x^6 + w*x^5 + x^4 + w^2*x^3 + w^2*x^2 + w^2*x + 1,
    x^8 + x^7 + w^2*x^6 + w^2*x^5 + x^4 + x^2 + w*x + w^2,
    x^5 + w^2*x^4 + w*x^2 + x + w,
    x^9 + w*x^7 + w*x^6 + w*x^5 + x^4 + w*x^3 + w*x^2 + w^2,
    x^9 + x^8 + w*x^7 + w*x^6 + w^2*x^4 + w^2*x^2 + w^2*x + 1,
    x^7 + w*x^5 + x^3 + w*x^2 + w^2*x + w,
    x^8 + x^7 + w^2*x^6 + x^5 + w*x^4 + w*x^3 + w^2
];
gens := [ (g * fp) mod (x^m - 1) : fp in f_polys ];
rows := [];
for sh in [0..k0-1] do
    row := [];
    for blk in gens do
        shifted := (x^sh * blk) mod (x^m - 1);
        row cat:= [ Coefficient(shifted, j) : j in [0..m-1] ];
    end for;
    Append(~rows, row);
end for;
C := LinearCode<F, n | rows>;
assert Dimension(C) eq k0;
// Verify exact Hermitian self-orthogonality C subset C^(perp_H)
Gmat := GeneratorMatrix(C);
C_conj := LinearCode<F, n | [ [ Gmat[i,j]^2 : j in [1..n] ] : i in [1..k0] ]>;
C_hdual := Dual(C_conj);
assert C subset C_hdual;
// Exact quantum minimum distance via MacWilliams dual weight distribution (pure or degenerate)
W := WeightDistribution(C);
WD := DualWeightDistribution(C);
Wmap := AssociativeArray();
for pair in W do Wmap[pair[1]] := pair[2]; end for;
dQ := Min([ pair[1] : pair in WD | pair[1] ge 1 and pair[2] gt (IsDefined(Wmap, pair[1]) select Wmap[pair[1]] else 0) ]);
dPure := Min([ pair[1] : pair in WD | pair[1] ge 1 and pair[2] gt 0 ]);
assert dQ eq 5;
assert dPure eq 5;
// Optional Grassl QECC package verification (uncomment if QuantumCode is installed):
// Q := QuantumCode(C); assert MinimumWeight(Q) eq 5;
printf "PASS: [[%o, %o, %o]]_2 (r=%o, m=%o, p=%o, d_pure=%o, live_codetables=[4,6])\n", n, n - 2*k0, dQ, 2*k0, m, p, dPure;
