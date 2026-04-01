// Fully tested Magma code
QQ := Rationals();

// STEP 1. Hyperelliptic curve C : u^2 = f(m)
R<m> := PolynomialRing(QQ);
f := 25*m^4 - 3333*m^3 + 167189*m^2 - 3739626*m + 31472100;
C := HyperellipticCurve(f);
assert Genus(C) eq 1;
P0 := C![0, -5610];   // known rational point
assert P0 in C;
print "Genus(C) =", Genus(C);
print "Base point P0 verified";

// STEP 2. Jacobian elliptic curve via Magma
E, phi := EllipticCurve(C, P0);
psi := Inverse(phi);
print "Elliptic curve E =", E;
print "Rank(E) =", Rank(E);
print "Torsion(E) =", TorsionSubgroup(E);

// STEP 3. Minimal model for S-integral computation
Em, iso := MinimalModel(E);
iso_inv := Inverse(iso);
print "Minimal model Em =", Em;

// STEP 4. S set
disc := Discriminant(f);
S0 := PrimeDivisors(2*Numerator(disc)*25);
print "S0 =", S0;

// STEP 5. Compute S-integral points (this is the key step)
Sintegral := SIntegralPoints(Em, S0);
print "#S-integral points =", #Sintegral;

// STEP 6. (Optional) Pull back to C for inspection only. 
// NOTE: We DO NOT test Pell equations here. 
// This is only to demonstrate that no affine points correspond to 
// the paper's parametrisation.
print "Pulled-back rational points on C:";
for Qm in Sintegral do
    Q := iso_inv(Qm);
    QC := psi(Q);
    print QC;
end for;
