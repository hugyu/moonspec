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
    (Ok(left), Ok(right)) => {
      let tolerance = 0.02
      let d = @moonspec.score_detailed(left, right, modified=true, tolerance~)
      fn peaks(s : @moonspec.Spectrum) -> Json {
        @json.to_json(
          s
          .peaks()
          .filter(p => {
            p.mz().is_finite() &&
            p.intensity().is_finite() &&
            p.intensity() >= 0.0
          })
          .map(p => [p.mz(), p.intensity()]),
        )
      }
      Json::object({
        "cosine": Json::number(@moonspec.cosine_similarity(left, right)),
        "modifiedCosine": @json.to_json(d.score),
        "query": peaks(left),
        "reference": peaks(right),
        "delta": @json.to_json(right.precursor_mz() - left.precursor_mz()),
        "tolerance": @json.to_json(tolerance),
        "matched": @json.to_json(d.matched_count),
        "pairs": @json.to_json(
          d.pairs.map(p => {
            (
              p.query_index,
              p.reference_index,
              if p.match_type == Direct {
                "direct"
              } else {
                "shifted"
              },
            )
          }),
        ),
        "spectralEntropy": Json::number(
          @moonspec.spectral_entropy_similarity(left, right),
        ),
      }).stringify()
    }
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
