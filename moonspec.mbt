///|
/// MoonSpec: MS/MS spectral similarity and retrieval for MoonBit.
///
/// A small, dependency-light library for tandem mass spectrometry:
/// MGF parsing, spectrum preprocessing, cosine / modified cosine /
/// spectral entropy similarity, and Top-K library search.
///

///|
/// A single centroided peak: mass-to-charge ratio and intensity.
pub struct Peak {
  mz : Double
  intensity : Double
}

///|
pub fn Peak::new(mz : Double, intensity : Double) -> Peak {
  { mz, intensity, }
}

///|
pub fn Peak::mz(self : Peak) -> Double {
  self.mz
}

///|
pub fn Peak::intensity(self : Peak) -> Double {
  self.intensity
}

///|
/// A tandem mass spectrum (one MS/MS scan).
pub struct Spectrum {
  title : String
  precursor_mz : Double
  charge : Int32
  peaks : Array[Peak]
}

///|
pub fn Spectrum::new(
  title : String,
  precursor_mz : Double,
  charge : Int32,
  peaks : Array[Peak],
) -> Spectrum {
  { title, precursor_mz, charge, peaks: peaks.copy(), }
}

///|
pub fn Spectrum::title(self : Spectrum) -> String {
  self.title
}

///|
pub fn Spectrum::precursor_mz(self : Spectrum) -> Double {
  self.precursor_mz
}

///|
pub fn Spectrum::charge(self : Spectrum) -> Int32 {
  self.charge
}

///|
pub fn Spectrum::peaks(self : Spectrum) -> Array[Peak] {
  self.peaks.copy()
}

///|
/// One result of a library search.
pub struct SearchHit {
  index : Int32
  title : String
  precursor_mz : Double
  score : Double
}

///|
pub fn SearchHit::index(self : SearchHit) -> Int32 {
  self.index
}

///|
pub fn SearchHit::title(self : SearchHit) -> String {
  self.title
}

///|
pub fn SearchHit::precursor_mz(self : SearchHit) -> Double {
  self.precursor_mz
}

///|
pub fn SearchHit::score(self : SearchHit) -> Double {
  self.score
}

// ---------------------------------------------------------------------------
// Small string helpers (kept local so the library stays dependency-light)
// ---------------------------------------------------------------------------

///|
fn is_space(c : Char) -> Bool {
  c == ' ' || c == '\t' || c == '\r' || c == '\n'
}

///|
fn trim(s : String) -> String {
  let a = s.to_array()
  let mut lo = 0
  let mut hi = a.length()
  while lo < hi && is_space(a[lo]) {
    lo = lo + 1
  }
  while hi > lo && is_space(a[hi - 1]) {
    hi = hi - 1
  }
  let out : Array[Char] = []
  for i in lo..<hi {
    out.push(a[i])
  }
  String::from_array(out)
}

///|
fn split_lines(s : String) -> Array[String] {
  let a = s.to_array()
  let lines : Array[String] = []
  let mut cur : Array[Char] = []
  for i in 0..<a.length() {
    if a[i] == '\n' {
      lines.push(String::from_array(cur))
      cur = []
    } else {
      cur.push(a[i])
    }
  }
  if cur.length() > 0 {
    lines.push(String::from_array(cur))
  }
  lines
}

///|
fn split_ws(s : String) -> Array[String] {
  let a = s.to_array()
  let out : Array[String] = []
  let mut cur : Array[Char] = []
  for i in 0..<a.length() {
    if is_space(a[i]) {
      if cur.length() > 0 {
        out.push(String::from_array(cur))
        cur = []
      }
    } else {
      cur.push(a[i])
    }
  }
  if cur.length() > 0 {
    out.push(String::from_array(cur))
  }
  out
}

///|
fn has_prefix(s : String, prefix : String) -> Bool {
  let a = s.to_array()
  let p = prefix.to_array()
  if p.length() > a.length() {
    return false
  }
  for i in 0..<p.length() {
    if a[i] != p[i] {
      return false
    }
  }
  true
}

///|
fn drop_prefix(s : String, prefix : String) -> String {
  let a = s.to_array()
  let p = prefix.to_array()
  let out : Array[Char] = []
  for i in p.length()..<a.length() {
    out.push(a[i])
  }
  String::from_array(out)
}

///|
/// Parse a decimal number such as `123.45`, `-1.2e3` or `2`.
/// Returns `None` for anything else instead of raising.
pub fn parse_double(s : String) -> Double? {
  let trimmed = trim(s)
  // Keep the existing decimal grammar while rounding to the nearest Double.
  guard trimmed.all(fn(c) {
    c.is_ascii_digit() ||
    c == '.' ||
    c == '+' ||
    c == '-' ||
    c == 'e' ||
    c == 'E'
  }) else {
    return None
  }
  Some(@string.parse_double(trimmed)) catch {
    _ => None
  }
}

///|
fn parse_charge(s : String) -> Int32? {
  // MGF may list multiple possible charges. Keep the first.
  let parts = split_ws(s)
  if parts.is_empty() {
    return None
  }
  let token = parts[0]
  let digits = token.to_array()
  let last = digits[digits.length() - 1]
  let signed = if last == '-' || last == '+' {
    ignore(digits.pop())
    if digits.is_empty() || digits[0] == '-' || digits[0] == '+' {
      return None
    }
    last.to_string() + String::from_array(digits)
  } else {
    token
  }
  Some(@string.parse_int(signed, radix=10)) catch {
    _ => None
  }
}

// ---------------------------------------------------------------------------
// MGF parsing
// ---------------------------------------------------------------------------

///|
/// Parse MGF text into spectra.
///
/// Supports the common subset: `BEGIN IONS` / `END IONS` blocks with
/// `TITLE=`, `PEPMASS=`, `CHARGE=` headers and `mz intensity` peak lines.
/// Unknown header lines are ignored. Malformed input returns `Err` with a
/// line number instead of crashing.
pub fn parse_mgf(text : String) -> Result[Array[Spectrum], String] {
  let lines = split_lines(text)
  let spectra : Array[Spectrum] = []
  let mut in_block = false
  let mut title = ""
  let mut precursor = 0.0
  let mut charge = 0
  let mut peaks : Array[Peak] = []
  for idx in 0..<lines.length() {
    let line = trim(lines[idx])
    let lineno = idx + 1
    if line == "" {
      continue
    }
    if line == "BEGIN IONS" {
      if in_block {
        return Err(
          "line \{lineno}: BEGIN IONS inside a block (missing END IONS)",
        )
      }
      in_block = true
      title = ""
      precursor = 0.0
      charge = 0
      peaks = []
      continue
    }
    if line == "END IONS" {
      if !in_block {
        return Err("line \{lineno}: END IONS without BEGIN IONS")
      }
      spectra.push({ title, precursor_mz: precursor, charge, peaks, })
      in_block = false
      continue
    }
    if !in_block {
      // Global header lines outside blocks are ignored.
      continue
    }
    if has_prefix(line, "TITLE=") {
      title = trim(drop_prefix(line, "TITLE="))
    } else if has_prefix(line, "NAME=") {
      if title == "" {
        title = trim(drop_prefix(line, "NAME="))
      }
    } else if has_prefix(line, "PEPMASS=") {
      let parts = split_ws(drop_prefix(line, "PEPMASS="))
      if parts.length() == 0 {
        return Err("line \{lineno}: empty PEPMASS")
      }
      match parse_double(parts[0]) {
        Some(v) => precursor = v
        None =>
          return Err("line \{lineno}: invalid PEPMASS value '\{parts[0]}'")
      }
    } else if has_prefix(line, "CHARGE=") {
      charge = match parse_charge(drop_prefix(line, "CHARGE=")) {
        Some(c) => c
        None => return Err("line \{lineno}: invalid charge")
      }
    } else {
      let parts = split_ws(line)
      if parts.length() >= 2 {
        match (parse_double(parts[0]), parse_double(parts[1])) {
          (Some(mz), Some(intensity)) => peaks.push({ mz, intensity, })
          _ =>
            // A `KEY=value` header we do not know: ignore it.
            if !has_prefix(line, "BEGIN") && is_header_line(line) {
              ()
            } else {
              return Err("line \{lineno}: malformed peak line '\{line}'")
            }
        }
      } else if is_header_line(line) {
        ()
      } else {
        return Err("line \{lineno}: malformed line '\{line}'")
      }
    }
  }
  if in_block {
    return Err("unexpected end of file: missing END IONS")
  }
  Ok(spectra)
}

///|
fn is_header_line(line : String) -> Bool {
  let a = line.to_array()
  for i in 0..<a.length() {
    if a[i] == '=' {
      return true
    }
    if is_space(a[i]) {
      return false
    }
  }
  false
}

// ---------------------------------------------------------------------------
// Preprocessing
// ---------------------------------------------------------------------------

///|
fn abs_d(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// Preprocess a spectrum:
/// - drop peaks below `min_relative_intensity` of the base peak,
/// - keep at most `top_n` strongest peaks (`top_n <= 0` keeps all),
/// - optionally apply a square-root intensity transform,
/// - return peaks sorted by m/z.
pub fn preprocess(
  spec : Spectrum,
  min_relative_intensity~ : Double = 0.01,
  top_n~ : Int32 = 0,
  sqrt_transform~ : Bool = true,
) -> Spectrum {
  let base = peak_scale(spec)
  let threshold = base * min_relative_intensity
  let kept : Array[Peak] = []
  for p in spec.peaks {
    if valid_peak(p) && p.intensity >= threshold && p.intensity > 0.0 {
      let intensity = if sqrt_transform {
        p.intensity.sqrt()
      } else {
        p.intensity
      }
      kept.push({ mz: p.mz, intensity, })
    }
  }
  if top_n > 0 && kept.length() > top_n {
    kept.sort_by(fn(a, b) { b.intensity.compare(a.intensity) })
    let trimmed : Array[Peak] = []
    for i in 0..<top_n {
      trimmed.push(kept[i])
    }
    trimmed.sort_by(fn(a, b) { a.mz.compare(b.mz) })
    return {
      title: spec.title,
      precursor_mz: spec.precursor_mz,
      charge: spec.charge,
      peaks: trimmed,
    }
  }
  kept.sort_by(fn(a, b) { a.mz.compare(b.mz) })
  {
    title: spec.title,
    precursor_mz: spec.precursor_mz,
    charge: spec.charge,
    peaks: kept,
  }
}

///|
fn valid_peak(p : Peak) -> Bool {
  p.mz.is_finite() && p.intensity.is_finite() && p.intensity >= 0.0
}

///|
fn peak_scale(spec : Spectrum) -> Double {
  let mut base = 0.0
  for p in spec.peaks {
    if valid_peak(p) && p.intensity > base {
      base = p.intensity
    }
  }
  base
}

///|
/// Divide by the largest intensity before summing or squaring.
fn scaled_peaks(spec : Spectrum) -> Spectrum {
  let scale = peak_scale(spec)
  let peaks : Array[Peak] = []
  for p in spec.peaks {
    if valid_peak(p) {
      peaks.push({
        mz: p.mz,
        intensity: if scale > 0.0 {
          p.intensity / scale
        } else {
          0.0
        },
      })
    }
  }
  { ..spec, peaks, }
}

///|
/// Drop invalid peaks and scale nonzero spectra to unit L2 norm.
pub fn l2_normalize(spec : Spectrum) -> Spectrum {
  let scaled = scaled_peaks(spec)
  let norm = l2_norm(scaled)
  if norm == 0.0 {
    return scaled
  }
  {
    ..scaled,
    peaks: scaled.peaks.map(p => { mz: p.mz, intensity: p.intensity / norm, }),
  }
}

// ---------------------------------------------------------------------------
// Peak matching and similarity
// ---------------------------------------------------------------------------

///|
/// Greedily match peaks of `a` to unused peaks of `b`.
///
/// A peak `pa` can match `pb` when `|pa.mz - pb.mz| <= tolerance`, or, when
/// `shift` is non-zero (modified cosine), when
/// `|pa.mz + shift - pb.mz| <= tolerance`. Peaks of `a` are processed in
/// decreasing intensity and each takes its closest available partner.
/// Returns matched index pairs `(index_in_a, index_in_b)`.
fn match_peaks(
  a : Spectrum,
  b : Spectrum,
  tolerance : Double,
  shift : Double,
) -> Array[(Int32, Int32)] {
  let order : Array[Int32] = []
  for i in 0..<a.peaks.length() {
    order.push(i)
  }
  order.sort_by(fn(x, y) { a.peaks[y].intensity.compare(a.peaks[x].intensity) })
  let used : Array[Bool] = []
  for _ in 0..<b.peaks.length() {
    used.push(false)
  }
  let pairs : Array[(Int32, Int32)] = []
  for i in order {
    let pa = a.peaks[i]
    let mut best = -1
    let mut best_dist = tolerance + 1.0
    for j in 0..<b.peaks.length() {
      if used[j] {
        continue
      }
      let pb = b.peaks[j]
      let d1 = abs_d(pa.mz - pb.mz)
      let d2 = if shift != 0.0 {
        abs_d(pa.mz + shift - pb.mz)
      } else {
        tolerance + 1.0
      }
      let d = if d1 < d2 { d1 } else { d2 }
      if d <= tolerance && d < best_dist {
        best = j
        best_dist = d
      }
    }
    if best >= 0 {
      used[best] = true
      pairs.push((i, best))
    }
  }
  pairs
}

///|
fn l2_norm(spec : Spectrum) -> Double {
  let mut sum_sq = 0.0
  for p in spec.peaks {
    sum_sq = sum_sq + p.intensity * p.intensity
  }
  sum_sq.sqrt()
}

///|
fn cosine_with_shift(
  a : Spectrum,
  b : Spectrum,
  tolerance : Double,
  shift : Double,
) -> Double {
  let a = scaled_peaks(a)
  let b = scaled_peaks(b)
  let na = l2_norm(a)
  let nb = l2_norm(b)
  if na <= 0.0 || nb <= 0.0 {
    return 0.0
  }
  let pairs = match_peaks(a, b, tolerance, shift)
  let mut dot = 0.0
  for pair in pairs {
    dot = dot + a.peaks[pair.0].intensity * b.peaks[pair.1].intensity
  }
  let score = dot / (na * nb)
  if score > 1.0 {
    1.0
  } else if score < 0.0 {
    0.0
  } else {
    score
  }
}

///|
/// Cosine similarity with m/z tolerance peak matching.
/// Intensities are used as given (apply `preprocess` first for the usual
/// sqrt transform); the score is in `[0, 1]`.
pub fn cosine_similarity(
  a : Spectrum,
  b : Spectrum,
  tolerance~ : Double = 0.02,
) -> Double {
  cosine_with_shift(a, b, tolerance, 0.0)
}

///|
/// Modified cosine similarity: peaks may also match after shifting by the
/// precursor m/z difference, which accounts for neutral losses / analogs.
pub fn modified_cosine_similarity(
  a : Spectrum,
  b : Spectrum,
  tolerance~ : Double = 0.02,
) -> Double {
  let shift = if a.precursor_mz.is_finite() &&
    a.precursor_mz > 0.0 &&
    b.precursor_mz.is_finite() &&
    b.precursor_mz > 0.0 {
    b.precursor_mz - a.precursor_mz
  } else {
    0.0
  }
  cosine_with_shift(a, b, tolerance, shift)
}

///|
/// Spectral entropy of a spectrum: `-sum(p * ln(p))` with
/// `p = intensity / total intensity`.
pub fn spectral_entropy(spec : Spectrum) -> Double {
  let spec = scaled_peaks(spec)
  let mut total = 0.0
  for p in spec.peaks {
    if p.intensity > 0.0 {
      total = total + p.intensity
    }
  }
  if total <= 0.0 {
    return 0.0
  }
  let mut entropy = 0.0
  for p in spec.peaks {
    if p.intensity > 0.0 {
      let prob = p.intensity / total
      if prob > 0.0 {
        entropy = entropy - prob * @math.ln(prob)
      }
    }
  }
  entropy
}

///|
/// Spectral entropy similarity (Li et al.): merge the two spectra
/// (matched peaks averaged, unmatched peaks halved, after normalizing
/// each spectrum to unit total intensity), then
/// `1 - (2 * H_merged - H_a - H_b) / ln(4)`. Score is in `[0, 1]`;
/// identical spectra score 1, disjoint spectra score near 0.
pub fn spectral_entropy_similarity(
  a : Spectrum,
  b : Spectrum,
  tolerance~ : Double = 0.02,
) -> Double {
  let a = scaled_peaks(a)
  let b = scaled_peaks(b)
  let mut total_a = 0.0
  let mut total_b = 0.0
  for p in a.peaks {
    if p.intensity > 0.0 {
      total_a = total_a + p.intensity
    }
  }
  for p in b.peaks {
    if p.intensity > 0.0 {
      total_b = total_b + p.intensity
    }
  }
  if total_a <= 0.0 || total_b <= 0.0 {
    return 0.0
  }
  let pairs = match_peaks(a, b, tolerance, 0.0)
  let matched_a : Array[Bool] = []
  let matched_b : Array[Bool] = []
  for _ in 0..<a.peaks.length() {
    matched_a.push(false)
  }
  for _ in 0..<b.peaks.length() {
    matched_b.push(false)
  }
  let merged : Array[Peak] = []
  for pair in pairs {
    matched_a[pair.0] = true
    matched_b[pair.1] = true
    let pa = a.peaks[pair.0].intensity / total_a
    let pb = b.peaks[pair.1].intensity / total_b
    merged.push({ mz: a.peaks[pair.0].mz, intensity: (pa + pb) * 0.5, })
  }
  for i in 0..<a.peaks.length() {
    if !matched_a[i] && a.peaks[i].intensity > 0.0 {
      merged.push({
        mz: a.peaks[i].mz,
        intensity: a.peaks[i].intensity / total_a * 0.5,
      })
    }
  }
  for j in 0..<b.peaks.length() {
    if !matched_b[j] && b.peaks[j].intensity > 0.0 {
      merged.push({
        mz: b.peaks[j].mz,
        intensity: b.peaks[j].intensity / total_b * 0.5,
      })
    }
  }
  let merged_spec : Spectrum = {
    title: "merged",
    precursor_mz: 0.0,
    charge: 0,
    peaks: merged,
  }
  let ha = spectral_entropy(a)
  let hb = spectral_entropy(b)
  let hm = spectral_entropy(merged_spec)
  let score = 1.0 - (2.0 * hm - ha - hb) / @math.ln(4.0)
  if score > 1.0 {
    1.0
  } else if score < 0.0 {
    0.0
  } else {
    score
  }
}

// ---------------------------------------------------------------------------
// Library search
// ---------------------------------------------------------------------------

///|
/// Search `library` for spectra similar to `query`.
///
/// Candidates are first filtered by precursor m/z window
/// (`precursor_tolerance`; pass a negative value to disable filtering),
/// then ranked by cosine similarity with `fragment_tolerance` peak
/// matching. Returns at most `top_k` hits, best first.
pub fn search_library(
  query : Spectrum,
  library : Array[Spectrum],
  top_k~ : Int32 = 10,
  precursor_tolerance~ : Double = 0.5,
  fragment_tolerance~ : Double = 0.02,
) -> Array[SearchHit] {
  let hits : Array[SearchHit] = []
  for i in 0..<library.length() {
    let cand = library[i]
    if precursor_tolerance >= 0.0 &&
      abs_d(cand.precursor_mz - query.precursor_mz) > precursor_tolerance {
      continue
    }
    let score = cosine_similarity(query, cand, tolerance=fragment_tolerance)
    hits.push({
      index: i,
      title: cand.title,
      precursor_mz: cand.precursor_mz,
      score,
    })
  }
  hits.sort_by(fn(x, y) { y.score.compare(x.score) })
  if top_k >= 0 && hits.length() > top_k {
    let out : Array[SearchHit] = []
    for i in 0..<top_k {
      out.push(hits[i])
    }
    return out
  }
  hits
}

// ---------------------------------------------------------------------------
// MSP parsing (NIST / MassBank style)
// ---------------------------------------------------------------------------

///|
fn lower_ascii(s : String) -> String {
  let out : Array[Char] = []
  for c in s.to_array() {
    if c >= 'A' && c <= 'Z' {
      out.push((c.to_int() + 32).unsafe_to_char())
    } else {
      out.push(c)
    }
  }
  String::from_array(out)
}

///|
fn slice_str(s : String, lo : Int32, hi : Int32) -> String {
  let a = s.to_array()
  let out : Array[Char] = []
  for i in lo..<hi {
    out.push(a[i])
  }
  String::from_array(out)
}

///|
fn index_of_char(s : String, target : Char) -> Int32 {
  let a = s.to_array()
  for i in 0..<a.length() {
    if a[i] == target {
      return i
    }
  }
  -1
}

///|
/// Parse MSP text (the NIST / MassBank text format) into spectra.
///
/// Each record is a block of `Key: value` header lines followed by peak
/// lines, separated from the next record by a blank line. Recognised
/// headers (case-insensitive): `Name` (title), `PrecursorMZ`,
/// `Charge` / `Precursor_charge`, and `Num Peaks`. Unknown headers are
/// ignored. Peak lines are `mz intensity` pairs; several pairs may share
/// one line separated by `;`, and a trailing annotation after the pair
/// is ignored. When `Num Peaks` is present it is checked against the
/// number of peaks actually read. Malformed input returns `Err` with a
/// line number instead of crashing.
pub fn parse_msp(text : String) -> Result[Array[Spectrum], String] {
  let lines = split_lines(text)
  let spectra : Array[Spectrum] = []
  let mut started = false
  let mut title = ""
  let mut precursor = 0.0
  let mut charge = 0
  let mut declared_peaks = -1
  let mut peaks : Array[Peak] = []
  for idx in 0..<lines.length() {
    let line = trim(lines[idx])
    let lineno = idx + 1
    if line == "" {
      if started {
        if declared_peaks >= 0 && declared_peaks != peaks.length() {
          return Err(
            "line \{lineno}: Num Peaks declares \{declared_peaks} but \{peaks.length()} peaks were read",
          )
        }
        spectra.push({ title, precursor_mz: precursor, charge, peaks, })
        started = false
        title = ""
        precursor = 0.0
        charge = 0
        declared_peaks = -1
        peaks = []
      }
      continue
    }
    if has_prefix(line, "//") {
      continue
    }
    let colon = index_of_char(line, ':')
    let first = split_ws(line)
    let looks_like_peak = first.length() >= 2 &&
      parse_double(first[0]) is Some(_) &&
      parse_double(first[1]) is Some(_)
    if colon > 0 && !looks_like_peak {
      // Header line `Key: value`.
      let key = lower_ascii(trim(slice_str(line, 0, colon)))
      let value = trim(slice_str(line, colon + 1, line.to_array().length()))
      if key == "name" && started && peaks.length() > 0 {
        // A new record starting without a separating blank line.
        if declared_peaks >= 0 && declared_peaks != peaks.length() {
          return Err(
            "line \{lineno}: Num Peaks declares \{declared_peaks} but \{peaks.length()} peaks were read",
          )
        }
        spectra.push({ title, precursor_mz: precursor, charge, peaks, })
        title = ""
        precursor = 0.0
        charge = 0
        declared_peaks = -1
        peaks = []
      }
      started = true
      if key == "name" {
        title = value
      } else if key == "precursormz" || key == "precursor_mz" {
        match parse_double(value) {
          Some(v) => precursor = v
          None =>
            return Err("line \{lineno}: invalid PrecursorMZ value '\{value}'")
        }
      } else if key == "charge" || key == "precursor_charge" {
        charge = match parse_charge(value) {
          Some(c) => c
          None => return Err("line \{lineno}: invalid charge")
        }
      } else if key == "num peaks" || key == "numpeaks" {
        declared_peaks = @string.parse_int(value, radix=10) catch {
          _ => return Err("line \{lineno}: invalid Num Peaks value '\{value}'")
        }
        if declared_peaks < 0 {
          return Err("line \{lineno}: invalid Num Peaks value '\{value}'")
        }
      }
      // Unknown headers (Formula, InChI, Comment, ...) are ignored.
      continue
    }
    // Peak line: one or more `mz intensity` pairs separated by `;`.
    if !started {
      return Err("line \{lineno}: peak line before any header")
    }
    let segments = split_char(line, ';')
    for seg in segments {
      let parts = split_ws(trim(seg))
      if parts.length() == 0 {
        continue
      }
      if parts.length() < 2 {
        return Err("line \{lineno}: malformed peak line '\{line}'")
      }
      match (parse_double(parts[0]), parse_double(parts[1])) {
        (Some(mz), Some(intensity)) => peaks.push({ mz, intensity, })
        _ => return Err("line \{lineno}: malformed peak line '\{line}'")
      }
    }
  }
  if started {
    if declared_peaks >= 0 && declared_peaks != peaks.length() {
      return Err(
        "end of file: Num Peaks declares \{declared_peaks} but \{peaks.length()} peaks were read",
      )
    }
    spectra.push({ title, precursor_mz: precursor, charge, peaks, })
  }
  Ok(spectra)
}

///|
fn split_char(s : String, sep : Char) -> Array[String] {
  let out : Array[String] = []
  let mut cur : Array[Char] = []
  for c in s.to_array() {
    if c == sep {
      out.push(String::from_array(cur))
      cur = []
    } else {
      cur.push(c)
    }
  }
  out.push(String::from_array(cur))
  out
}

// ---------------------------------------------------------------------------
// Denoising: peak merging and artefact removal
// ---------------------------------------------------------------------------

///|
/// Merge peaks whose m/z values lie within `tolerance` of each other.
///
/// Centroided spectra from profile data often contain several peaks for
/// what is really one fragment ion; merging them first makes similarity
/// scores more stable. Peaks are sorted by m/z and grouped by chaining
/// (consecutive peaks at most `tolerance` apart join one cluster); each
/// cluster becomes one peak with summed intensity and the
/// intensity-weighted mean m/z. Title, precursor and charge are kept.
pub fn merge_peaks(spec : Spectrum, tolerance~ : Double = 0.02) -> Spectrum {
  let sorted = spec.peaks.copy()
  sorted.sort_by(fn(a, b) { a.mz.compare(b.mz) })
  let merged : Array[Peak] = []
  let mut cluster_mz_sum = 0.0
  let mut cluster_intensity = 0.0
  let mut last_mz = 0.0
  let mut in_cluster = false
  for p in sorted {
    if in_cluster && p.mz - last_mz <= tolerance {
      cluster_mz_sum = cluster_mz_sum + p.mz * p.intensity
      cluster_intensity = cluster_intensity + p.intensity
    } else {
      if in_cluster {
        let mz = if cluster_intensity > 0.0 {
          cluster_mz_sum / cluster_intensity
        } else {
          last_mz
        }
        merged.push({ mz, intensity: cluster_intensity, })
      }
      cluster_mz_sum = p.mz * p.intensity
      cluster_intensity = p.intensity
      in_cluster = true
    }
    last_mz = p.mz
  }
  if in_cluster {
    let mz = if cluster_intensity > 0.0 {
      cluster_mz_sum / cluster_intensity
    } else {
      last_mz
    }
    merged.push({ mz, intensity: cluster_intensity, })
  }
  {
    title: spec.title,
    precursor_mz: spec.precursor_mz,
    charge: spec.charge,
    peaks: merged,
  }
}

///|
/// Remove peaks within `tolerance` of the precursor m/z.
///
/// The surviving precursor ion is a common artefact in MS/MS spectra
/// and can dominate similarity scores; library-search pipelines
/// usually drop it. Spectra without a precursor (`precursor_mz <= 0`)
/// are returned unchanged.
pub fn remove_precursor_peak(
  spec : Spectrum,
  tolerance~ : Double = 0.5,
) -> Spectrum {
  if spec.precursor_mz <= 0.0 {
    return spec
  }
  let kept : Array[Peak] = []
  for p in spec.peaks {
    if abs_d(p.mz - spec.precursor_mz) > tolerance {
      kept.push(p)
    }
  }
  {
    title: spec.title,
    precursor_mz: spec.precursor_mz,
    charge: spec.charge,
    peaks: kept,
  }
}

///|
/// Keep only peaks with `min_mz <= mz <= max_mz` (inclusive bounds).
/// Useful for restricting a spectrum to the fragment range an
/// instrument actually measured reliably.
pub fn filter_mz_range(
  spec : Spectrum,
  min_mz : Double,
  max_mz : Double,
) -> Spectrum {
  let kept : Array[Peak] = []
  for p in spec.peaks {
    if p.mz >= min_mz && p.mz <= max_mz {
      kept.push(p)
    }
  }
  {
    title: spec.title,
    precursor_mz: spec.precursor_mz,
    charge: spec.charge,
    peaks: kept,
  }
}

// ---------------------------------------------------------------------------
// Inverted-index library search
// ---------------------------------------------------------------------------

///|
/// An inverted index over a spectral library for faster search.
///
/// Library peaks are bucketed by fragment m/z (`bin_width` Da per bin);
/// a query only scores library spectra that share at least one fragment
/// bin with it (expanded to cover the fragment tolerance), instead of
/// scoring the whole library. Scoring itself is the exact cosine
/// similarity, so scores match `search_library`; the difference is
/// that spectra sharing no fragment peak with the query (score 0) are
/// omitted rather than returned.
pub struct SpectralIndex {
  library : Array[Spectrum]
  bin_width : Double
  // (bin, library index) pairs sorted by bin, one per spectrum per bin.
  entries : Array[(Int32, Int32)]
}

///|
fn mz_bin(mz : Double, bin_width : Double) -> Int32 {
  (mz / bin_width).to_int()
}

///|
/// Build an inverted index over `library`. `bin_width` is the fragment
/// m/z bucket size in Da (values <= 0 fall back to 1.0). Smaller bins
/// prune more candidates but store more entries.
pub fn build_index(
  library : Array[Spectrum],
  bin_width~ : Double = 1.0,
) -> SpectralIndex {
  let width = if bin_width > 0.0 { bin_width } else { 1.0 }
  let entries : Array[(Int32, Int32)] = []
  for i in 0..<library.length() {
    let seen_bins : Array[Int32] = []
    for p in library[i].peaks {
      if !valid_peak(p) {
        continue
      }
      let bin = mz_bin(p.mz, width)
      let mut seen = false
      for b in seen_bins {
        if b == bin {
          seen = true
        }
      }
      if !seen {
        seen_bins.push(bin)
        entries.push((bin, i))
      }
    }
  }
  entries.sort_by(fn(x, y) { x.0.compare(y.0) })
  { library: library.copy(), bin_width: width, entries, }
}

///|
/// Number of spectra in the indexed library.
pub fn SpectralIndex::size(self : SpectralIndex) -> Int32 {
  self.library.length()
}

///|
fn lower_bound(entries : Array[(Int32, Int32)], bin : Int32) -> Int32 {
  let mut lo = 0
  let mut hi = entries.length()
  while lo < hi {
    let mid = (lo + hi) / 2
    if entries[mid].0 < bin {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo
}

///|
/// Search the indexed library for spectra similar to `query`.
///
/// Candidate spectra are those sharing a fragment m/z bin with the
/// query (bins overlapping `mz +- fragment_tolerance`), then filtered
/// by precursor window and ranked by exact cosine similarity, exactly
/// like `search_library`. Zero-score spectra are omitted.
pub fn SpectralIndex::search(
  self : SpectralIndex,
  query : Spectrum,
  top_k~ : Int32 = 10,
  precursor_tolerance~ : Double = 0.5,
  fragment_tolerance~ : Double = 0.02,
) -> Array[SearchHit] {
  let candidate : Array[Bool] = []
  for _ in 0..<self.library.length() {
    candidate.push(false)
  }
  for p in query.peaks {
    if !valid_peak(p) {
      continue
    }
    let lo_bin = mz_bin(p.mz - fragment_tolerance, self.bin_width)
    let hi_bin = mz_bin(p.mz + fragment_tolerance, self.bin_width)
    let mut i = lower_bound(self.entries, lo_bin)
    while i < self.entries.length() && self.entries[i].0 <= hi_bin {
      candidate[self.entries[i].1] = true
      i = i + 1
    }
  }
  let hits : Array[SearchHit] = []
  for i in 0..<self.library.length() {
    if !candidate[i] {
      continue
    }
    let cand = self.library[i]
    if precursor_tolerance >= 0.0 &&
      abs_d(cand.precursor_mz - query.precursor_mz) > precursor_tolerance {
      continue
    }
    let score = cosine_similarity(query, cand, tolerance=fragment_tolerance)
    if score > 0.0 {
      hits.push({
        index: i,
        title: cand.title,
        precursor_mz: cand.precursor_mz,
        score,
      })
    }
  }
  hits.sort_by(fn(x, y) { y.score.compare(x.score) })
  if top_k >= 0 && hits.length() > top_k {
    let out : Array[SearchHit] = []
    for i in 0..<top_k {
      out.push(hits[i])
    }
    return out
  }
  hits
}

///|
fn binary_peak_positions(spectrum : Spectrum) -> Array[Double] {
  let positions = spectrum.peaks.filter_map(peak => {
    if valid_peak(peak) && peak.intensity > 0.0 {
      Some(peak.mz)
    } else {
      None
    }
  })
  positions.sort()
  let unique : Array[Double] = []
  for mz in positions {
    if unique.last() != Some(mz) {
      unique.push(mz)
    }
  }
  unique
}

///|
/// Tanimoto (Jaccard) similarity of positive-intensity peak positions.
/// Exact duplicate positions count once per spectrum. Match as many distinct
/// positions as possible one-to-one within the absolute m/z tolerance.
pub fn tanimoto_similarity(
  a : Spectrum,
  b : Spectrum,
  tolerance~ : Double = 0.02,
) -> Double {
  guard tolerance >= 0.0 else { return 0.0 }
  let left = binary_peak_positions(a)
  let right = binary_peak_positions(b)
  let mut i = 0
  let mut j = 0
  let mut overlap = 0
  while i < left.length() && j < right.length() {
    let delta = left[i] - right[j]
    if delta < -tolerance {
      i += 1
    } else if delta > tolerance {
      j += 1
    } else {
      overlap += 1
      i += 1
      j += 1
    }
  }
  let union = left.length() + right.length() - overlap
  if union == 0 {
    0.0
  } else {
    overlap.to_double() / union.to_double()
  }
}
