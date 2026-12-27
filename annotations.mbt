///|
/// Estimate neutral monoisotopic mass from an ion's m/z and signed charge.
/// `isotope_index` counts 13C substitutions relative to the monoisotopic ion.
/// Returns None for unsupported adducts, incompatible charges, or invalid masses.
pub fn neutral_mass(
  precursor_mz : Double,
  charge : Int32,
  adduct : String,
  isotope_index~ : Int32 = 0,
) -> Double? {
  let proton = 1.007276466621
  let (expected_charge, shift) = match adduct {
    "[M+H]+" => (1, proton)
    "[M+Na]+" => (1, 22.989220702)
    "[M+K]+" => (1, 38.963157906)
    "[M+NH4]+" => (1, 18.033825553)
    "[M-H]-" => (-1, -proton)
    "[M+Cl]-" => (-1, 34.969401262)
    "[M+2H]2+" => (2, 2.0 * proton)
    "[M-2H]2-" => (-2, -2.0 * proton)
    _ => return None
  }
  guard charge == expected_charge &&
    precursor_mz.is_finite() &&
    precursor_mz > 0.0 &&
    isotope_index >= 0 else {
    return None
  }
  let mass = precursor_mz * charge.abs().to_double() -
    shift -
    isotope_index.to_double() * 1.00335483507
  if mass.is_finite() && mass > 0.0 {
    Some(mass)
  } else {
    None
  }
}
