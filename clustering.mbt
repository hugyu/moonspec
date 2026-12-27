///|
/// A cluster seeded by the first member in input order.
pub struct SpectrumCluster {
  representative : Spectrum
  members : Array[Int32]
}

///|
pub fn SpectrumCluster::representative(self : SpectrumCluster) -> Spectrum {
  self.representative
}

///|
/// Zero-based indices into the original input, including the representative.
pub fn SpectrumCluster::members(self : SpectrumCluster) -> Array[Int32] {
  self.members.copy()
}

///|
/// Process spectra in input order. Assign each spectrum to the first cluster
/// whose representative meets the inclusive cosine threshold. If none match,
/// seed a new cluster. Representatives stay fixed throughout clustering.
pub fn cluster_spectra(
  spectra : Array[Spectrum],
  threshold~ : Double = 0.8,
  tolerance~ : Double = 0.02,
) -> Array[SpectrumCluster] {
  let clusters : Array[SpectrumCluster] = []
  for i, spectrum in spectra {
    for cluster in clusters {
      if cosine_similarity(spectrum, cluster.representative, tolerance~) >=
        threshold {
        cluster.members.push(i)
        break
      }
    } nobreak {
      clusters.push({ representative: spectrum, members: [i], })
    }
  }
  clusters
}
