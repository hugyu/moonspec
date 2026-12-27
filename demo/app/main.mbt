///|
fn read_spectrum(
  input : String,
  label : String,
) -> Result[@moonspec.Spectrum, String] {
  match @moonspec.parse_mgf(input) {
    Ok([spectrum]) if !spectrum.peaks().is_empty() => Ok(spectrum)
    Ok(_) => Err("\{label}: enter exactly one MGF spectrum with peaks.")
    Err(error) => Err("\{label}: \{error}")
  }
}

///|
fn compare(a : String, b : String) -> String {
  match (read_spectrum(a, "Spectrum A"), read_spectrum(b, "Spectrum B")) {
    (Ok(left), Ok(right)) =>
      Json::object({
        "cosine": Json::number(@moonspec.cosine_similarity(left, right)),
        "modifiedCosine": Json::number(
          @moonspec.modified_cosine_similarity(left, right),
        ),
        "spectralEntropy": Json::number(
          @moonspec.spectral_entropy_similarity(left, right),
        ),
      }).stringify()
    (Err(error), _) | (_, Err(error)) =>
      Json::object({ "error": Json::string(error) }).stringify()
  }
}

///|
extern "js" fn install(compare : (String, String) -> String) =
  #|(compare) => { globalThis.moonspecCompare = (a, b) => JSON.parse(compare(a, b)); }

///|
fn main {
  install(compare)
}
