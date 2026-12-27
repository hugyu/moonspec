///|
priv suberror MzmlError {
  MzmlError(String)
}

///|
priv struct XmlScanner {
  text : String
  mut pos : Int32
}

///|
priv struct XmlTag {
  name : String
  attributes : Map[String, StringView]
  closing : Bool
  empty : Bool
  start : Int32
}

///|
fn XmlScanner::at(self : XmlScanner, c : Char) -> Bool {
  self.pos < self.text.length() && self.text[self.pos].to_int() == c.to_int()
}

///|
fn XmlScanner::rest(self : XmlScanner) -> StringView {
  self.text.exact_view(start=self.pos)
}

///|
fn XmlScanner::skip_space(self : XmlScanner) -> Unit {
  while self.at(' ') || self.at('\t') || self.at('\r') || self.at('\n') {
    self.pos += 1
  }
}

///|
fn XmlScanner::name(self : XmlScanner) -> String raise MzmlError {
  let start = self.pos
  while self.pos < self.text.length() {
    guard self.text[self.pos].to_char() is Some(c) &&
      (
        c.is_ascii_alphabetic() ||
        c.is_ascii_digit() ||
        c == '_' ||
        c == ':' ||
        c == '-' ||
        c == '.'
      ) else {
      break
    }
    self.pos += 1
  }
  guard self.pos > start else { raise MzmlError("expected XML name") }
  self.text.exact_view(start~, end=self.pos).to_owned()
}

///|
fn XmlScanner::next(self : XmlScanner) -> XmlTag? raise MzmlError {
  while self.rest().find("<") is Some(offset) {
    self.pos += offset
    let start = self.pos
    let rest = self.rest()
    let terminator = if rest.has_prefix("<!--") {
      Some((4, "-->"))
    } else if rest.has_prefix("<?") {
      Some((2, "?>"))
    } else {
      None
    }
    if terminator is Some((prefix, end)) {
      self.pos += prefix
      guard self.rest().find(end) is Some(length) else {
        raise MzmlError("unterminated XML comment or processing instruction")
      }
      self.pos += length + end.length()
      continue
    }
    self.pos += 1
    let closing = self.at('/')
    if closing {
      self.pos += 1
    }
    let name = self.name()
    let attributes = Map([])
    self.skip_space()
    while !closing && !self.at('>') && !self.at('/') {
      let key = self.name()
      self.skip_space()
      guard self.at('=') else {
        raise MzmlError("expected '=' after XML attribute")
      }
      self.pos += 1
      self.skip_space()
      let quote = if self.at('"') {
        "\""
      } else if self.at('\'') {
        "'"
      } else {
        raise MzmlError("expected quoted XML attribute")
      }
      self.pos += 1
      guard self.rest().find(quote) is Some(length) else {
        raise MzmlError("unterminated XML attribute")
      }
      attributes[key] = self.text.exact_view(
        start=self.pos,
        end=self.pos + length,
      )
      self.pos += length + 1
      self.skip_space()
    }
    let empty = !closing && self.at('/')
    if empty {
      self.pos += 1
    }
    guard self.at('>') else { raise MzmlError("expected '>' after XML tag") }
    self.pos += 1
    return Some({ name, attributes, closing, empty, start, })
  }
  None
}

///|
priv struct MzmlBinary {
  mut kind : String
  mut width : Int32
  mut compression : String
  mut start : Int32
  mut payload : StringView?
}

///|
priv struct MzmlSpectrum {
  id : String
  count : StringView?
  mut ms2 : Bool
  mut selected_ion_seen : Bool
  mut precursor : StringView?
  mut charge : StringView?
  arrays : Array[MzmlBinary]
}

///|
fn MzmlBinary::decode(
  self : MzmlBinary,
  count : StringView?,
) -> Array[Double] raise MzmlError {
  guard self.compression == "" ||
    self.compression == "MS:1000576" ||
    self.compression == "MS:1000574" else {
    raise MzmlError("unsupported \{self.compression} compression")
  }
  let width = self.width
  guard width != 0 else {
    raise MzmlError("expected a 32-bit or 64-bit float binary array")
  }
  guard self.payload is Some(payload) else {
    raise MzmlError("missing binary payload")
  }
  let bytes = @base64.decode(payload, ignore_whitespace=true) catch {
    _ => raise MzmlError("invalid base64 binary payload")
  }
  let bytes = if self.compression == "MS:1000574" {
    // Bound expansion even when the document omits defaultArrayLength.
    let max_bytes = 64 * 1024 * 1024
    let limit = match count {
      Some(value) => {
        let length = @string.parse_int(value) catch {
          _ => raise MzmlError("invalid defaultArrayLength")
        }
        guard length >= 0 else { raise MzmlError("invalid defaultArrayLength") }
        if length > max_bytes / width {
          max_bytes
        } else {
          length * width
        }
      }
      None => max_bytes
    }
    inflate_zlib(bytes, limit)
  } else {
    bytes
  }
  guard bytes.length() % width == 0 else {
    if width == 4 {
      raise MzmlError("binary payload length is not a multiple of four bytes")
    }
    raise MzmlError("binary payload length is not a multiple of eight bytes")
  }
  Array::makei(bytes.length() / width, fn(i) {
    let mut bits = 0UL
    for j in 0..<width {
      bits = bits | (bytes[i * width + j].to_uint64() << (j * 8))
    }
    if width == 4 {
      Float::reinterpret_from_uint(bits.to_uint()).to_double()
    } else {
      bits.reinterpret_as_double()
    }
  })
}

///|
fn MzmlSpectrum::finish(self : MzmlSpectrum) -> Spectrum raise MzmlError {
  let mut mz = None
  let mut intensity = None
  for array in self.arrays {
    match array.kind {
      "MS:1000514" => {
        guard mz is None else { raise MzmlError("duplicate m/z array") }
        mz = Some(array.decode(self.count))
      }
      "MS:1000515" => {
        guard intensity is None else {
          raise MzmlError("duplicate intensity array")
        }
        intensity = Some(array.decode(self.count))
      }
      _ => ()
    }
  }
  let peaks = match (mz, intensity) {
    (Some(mz), Some(intensity)) => {
      guard mz.length() == intensity.length() else {
        raise MzmlError("m/z and intensity arrays have different lengths")
      }
      Array::makei(mz.length(), fn(i) { Peak::new(mz[i], intensity[i]) })
    }
    (None, None) if self.count == Some("0") => []
    _ => raise MzmlError("missing m/z or intensity array")
  }
  if self.count is Some(count) {
    let expected = @string.parse_int(count) catch {
      _ => raise MzmlError("invalid defaultArrayLength")
    }
    guard expected == peaks.length() else {
      raise MzmlError("peak count does not match defaultArrayLength")
    }
  }
  let precursor = match self.precursor {
    Some(value) =>
      @string.parse_double(value) catch {
        _ => raise MzmlError("invalid selected ion m/z")
      }
    None => 0.0
  }
  let charge = match self.charge {
    Some(value) =>
      @string.parse_int(value) catch {
        _ => raise MzmlError("invalid charge state")
      }
    None => 0
  }
  Spectrum::new(self.id, precursor, charge, peaks)
}

///|
fn parse_mzml_document(scanner : XmlScanner) -> Array[Spectrum] raise MzmlError {
  let spectra = []
  let stack : Array[String] = []
  let mut seen_mzml = false
  let mut spectrum : MzmlSpectrum? = None
  let mut binary : MzmlBinary? = None
  while scanner.next() is Some(tag) {
    let parent = stack.last()
    if tag.closing {
      guard stack.pop() == Some(tag.name) else {
        raise MzmlError("unexpected closing tag </\{tag.name}>")
      }
    }
    if !tag.closing {
      match tag.name {
        "mzML" => seen_mzml = true
        "spectrum" => {
          guard spectrum is None else { raise MzmlError("nested spectrum") }
          spectrum = Some({
            id: @html.decode(tag.attributes.get("id").unwrap_or("")),
            count: tag.attributes.get("defaultArrayLength"),
            ms2: false,
            selected_ion_seen: false,
            precursor: None,
            charge: None,
            arrays: [],
          })
        }
        _ => ()
      }
    }
    if spectrum is Some(current) {
      if tag.closing || tag.empty {
        match tag.name {
          "selectedIon" => current.selected_ion_seen = true
          "spectrum" => {
            if current.ms2 {
              let parsed = current.finish() catch {
                MzmlError(message) =>
                  raise MzmlError("spectrum '\{current.id}': \{message}")
              }
              spectra.push(parsed)
            }
            spectrum = None
          }
          _ => ()
        }
      }
      match tag.name {
        "binaryDataArray" =>
          if tag.closing {
            binary = None
          } else if !tag.empty {
            guard binary is None else {
              raise MzmlError("nested binaryDataArray")
            }
            let array = {
              kind: "",
              width: 0,
              compression: "",
              start: 0,
              payload: None,
            }
            current.arrays.push(array)
            binary = Some(array)
          }
        "binary" =>
          if binary is Some(array) {
            if tag.closing {
              array.payload = Some(
                scanner.text.exact_view(start=array.start, end=tag.start),
              )
            } else if tag.empty {
              array.payload = Some("")
            } else {
              array.start = scanner.pos
            }
          }
        "cvParam" if !tag.closing => {
          let accession = tag.attributes.get("accession").unwrap_or("")
          let value = tag.attributes.get("value")
          match parent {
            Some("spectrum") if accession == "MS:1000511" =>
              current.ms2 = value == Some("2")
            Some("selectedIon") if !current.selected_ion_seen =>
              match accession {
                "MS:1000744" => current.precursor = value
                "MS:1000041" => current.charge = value
                _ => ()
              }
            Some("binaryDataArray") =>
              if binary is Some(array) {
                match accession {
                  "MS:1000514" | "MS:1000515" =>
                    array.kind = accession.to_owned()
                  "MS:1000523" => array.width = 8
                  "MS:1000521" => array.width = 4
                  "MS:1000574"
                  | "MS:1002312"
                  | "MS:1002313"
                  | "MS:1002314"
                  | "MS:1002746"
                  | "MS:1002747"
                  | "MS:1002748" => array.compression = accession.to_owned()
                  _ => ()
                }
              }
            _ => ()
          }
        }
        _ => ()
      }
    }
    if !tag.closing && !tag.empty {
      stack.push(tag.name)
    }
  }
  guard stack.is_empty() else { raise MzmlError("unexpected end of XML") }
  guard seen_mzml else { raise MzmlError("missing mzML element") }
  spectra
}

///|
/// Parse MS2 spectra from mzML using inline CV parameters and little-endian
/// 32-bit or 64-bit float peak arrays, either uncompressed or zlib-compressed. The first selected ion supplies
/// precursor metadata, with zero for missing values.
pub fn parse_mzml(text : String) -> Result[Array[Spectrum], String] {
  let scanner = { text, pos: 0, }
  Ok(parse_mzml_document(scanner)) catch {
    MzmlError(message) => Err("mzML: \{message}")
  }
}
