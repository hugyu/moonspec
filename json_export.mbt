///|
fn write_json_string(out : StringBuilder, value : String) -> Unit {
  let hex = "0123456789abcdef".to_array()
  out.write_char('"')
  for ch in value {
    match ch {
      '"' => out.write_string("\\\"")
      '\\' => out.write_string("\\\\")
      '\n' => out.write_string("\\n")
      '\r' => out.write_string("\\r")
      '\t' => out.write_string("\\t")
      _ => {
        let code = ch.to_int()
        if code < 32 {
          out.write_string("\\u00")
          out.write_char(hex[code / 16])
          out.write_char(hex[code % 16])
        } else {
          out.write_char(ch)
        }
      }
    }
  }
  out.write_char('"')
}

///|
fn json_number(value : Double) -> String {
  if value.is_finite() {
    value.to_string()
  } else {
    "null"
  }
}

///|
/// Serialize spectrum metadata and peaks as a JSON object.
/// Non-finite floating-point values are emitted as null.
pub fn spectrum_to_json(spec : Spectrum) -> String {
  let out = StringBuilder()
  out.write_string("{\"title\":")
  write_json_string(out, spec.title)
  out.write_string(
    ",\"precursor_mz\":\{json_number(spec.precursor_mz)},\"charge\":\{spec.charge},\"peaks\":[",
  )
  for i, peak in spec.peaks {
    if i > 0 {
      out.write_char(',')
    }
    out.write_string(
      "{\"mz\":\{json_number(peak.mz)},\"intensity\":\{json_number(peak.intensity)}}",
    )
  }
  out.write_string("]}")
  out.to_string()
}

///|
/// Serialize search hits as a JSON array in their supplied order.
/// Non-finite floating-point values are emitted as null.
pub fn search_results_to_json(hits : Array[SearchHit]) -> String {
  let out = StringBuilder()
  out.write_char('[')
  for i, hit in hits {
    if i > 0 {
      out.write_char(',')
    }
    out.write_string("{\"index\":\{hit.index},\"title\":")
    write_json_string(out, hit.title)
    out.write_string(
      ",\"precursor_mz\":\{json_number(hit.precursor_mz)},\"score\":\{json_number(hit.score)}}",
    )
  }
  out.write_char(']')
  out.to_string()
}
