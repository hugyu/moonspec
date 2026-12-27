///|
/// Replace fragment m/z values with positive, finite precursor-minus-fragment
/// differences sorted by loss. Keep intensities and spectrum metadata.
/// A missing or invalid precursor yields an empty peak list.
pub fn neutral_loss_spectrum(spec : Spectrum) -> Spectrum {
  let peaks : Array[Peak] = []
  if spec.precursor_mz.is_finite() && spec.precursor_mz > 0.0 {
    for peak in spec.peaks {
      let loss = spec.precursor_mz - peak.mz
      if loss.is_finite() && loss > 0.0 {
        peaks.push({ mz: loss, intensity: peak.intensity, })
      }
    }
    peaks.sort_by(fn(a, b) { a.mz.compare(b.mz) })
  }
  {
    title: spec.title,
    precursor_mz: spec.precursor_mz,
    charge: spec.charge,
    peaks,
  }
}

///|
/// Compute cosine similarity using precursor-minus-fragment differences.
pub fn neutral_loss_cosine_similarity(
  a : Spectrum,
  b : Spectrum,
  tolerance~ : Double = 0.02,
) -> Double {
  cosine_similarity(
    neutral_loss_spectrum(a),
    neutral_loss_spectrum(b),
    tolerance~,
  )
}
