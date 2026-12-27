///|
/// Serialize spectra as MGF, keeping their input and peak order.
/// Titles are written on one line and peak values should be finite.
pub fn write_mgf(spectra : Array[Spectrum]) -> String {
  let output = StringBuilder()
  for i, spectrum in spectra {
    if i > 0 {
      output.write_char('\n')
    }
    let title = spectrum.title
      .replace_all(old="\r", new=" ")
      .replace_all(old="\n", new=" ")
    output.write_string(
      "BEGIN IONS\nTITLE=\{title}\nPEPMASS=\{spectrum.precursor_mz}\n",
    )
    if spectrum.charge != 0 {
      let charge = spectrum.charge.to_string()
      let line = if spectrum.charge > 0 {
        "\{charge}+"
      } else {
        "\{charge.exact_view(start=1)}-"
      }
      output.write_string("CHARGE=\{line}\n")
    }
    for peak in spectrum.peaks {
      output.write_string("\{peak.mz} \{peak.intensity}\n")
    }
    output.write_string("END IONS\n")
  }
  output.to_string()
}
