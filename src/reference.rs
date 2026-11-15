//! La referencia: simulada por composición de bases o leída de un FASTA, y
//! publicada siempre como `reference.fa`.
//!
//! La lectura acepta A, C, G, T y N en mayúscula o minúscula, fines de línea
//! LF o CRLF y líneas de ancho desigual; guarda las bases en mayúscula y
//! conserva la N tal cual. Cualquier otro carácter se rechaza diciendo la
//! secuencia y la posición (base 1).

use std::io::{self, Write};

use crate::rng::{RootSeed, WordSource, neumaier_sum, open_unit};

/// Una secuencia de la referencia, en mayúsculas.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Sequence {
    pub id: String,
    pub bases: Vec<u8>,
}

/// Las secuencias en el orden del FASTA o de la configuración.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Reference {
    pub sequences: Vec<Sequence>,
}

/// Ancho de línea de los FASTA que escribe el programa. Es el que usa
/// `bcftools consensus`, de modo que sus salidas se comparan byte a byte.
pub const FASTA_LINE_WIDTH: usize = 60;

/// Un identificador de secuencia o de individuo admisible en el VCF, en los
/// nombres de lectura y en los de fichero: letras y cifras ASCII y `_ . | + -`,
/// sin empezar por `.`.
pub fn check_identifier(kind: &str, id: &str) -> Result<(), String> {
    let valid = !id.is_empty()
        && !id.starts_with('.')
        && id
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || b"_.|+-".contains(&byte));
    if valid {
        Ok(())
    } else {
        Err(format!(
            "{kind} «{id}» no es válido: solo se admiten letras y cifras ASCII y `_ . | + -`, \
             sin empezar por `.`"
        ))
    }
}

impl Reference {
    /// Lee un FASTA. Rechaza secuencias vacías, identificadores repetidos o
    /// inválidos y cualquier carácter que no sea A, C, G, T o N.
    pub fn parse_fasta(text: &[u8]) -> Result<Self, String> {
        // Dos formas de un FASTA de texto que no se leen y cuyo error, sin
        // esto, no orientaba (hallazgo C-5 de la revisión de la versión
        // 0.5.0; caso límite 136): una marca de orden de bytes daba «bases
        // antes de la primera cabecera», como un FASTA comprimido, y los
        // finales de línea solo CR, «la secuencia está vacía». Solo cambia el
        // mensaje: los dos se siguen rechazando.
        if text.starts_with(b"\xEF\xBB\xBF") {
            return Err(
                "el FASTA empieza con una marca de orden de bytes (BOM, la que \
                        añaden algunos editores de Windows): guárdalo sin ella"
                    .to_owned(),
            );
        }
        let cr_only = text
            .iter()
            .enumerate()
            .any(|(at, byte)| *byte == b'\r' && text.get(at + 1) != Some(&b'\n'));
        let mut sequences: Vec<Sequence> = Vec::new();
        for (line_index, raw) in text.split(|byte| *byte == b'\n').enumerate() {
            let line = raw.strip_suffix(b"\r").unwrap_or(raw);
            if let Some(header) = line.strip_prefix(b">") {
                let header = String::from_utf8_lossy(header);
                let id = header.split_whitespace().next().unwrap_or("").to_owned();
                check_identifier("el identificador de secuencia del FASTA", &id)?;
                if sequences.iter().any(|sequence| sequence.id == id) {
                    return Err(format!("la secuencia «{id}» aparece dos veces en el FASTA"));
                }
                sequences.push(Sequence {
                    id,
                    bases: Vec::new(),
                });
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let Some(sequence) = sequences.last_mut() else {
                return Err(format!(
                    "el FASTA tiene bases antes de la primera cabecera (línea {})",
                    line_index + 1
                ));
            };
            for byte in line {
                let base = byte.to_ascii_uppercase();
                if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N') {
                    return Err(format!(
                        "carácter «{}» no admitido en la secuencia «{}», posición {} \
                         (solo A, C, G, T y N)",
                        char::from(*byte).escape_default(),
                        sequence.id,
                        sequence.bases.len() + 1
                    ));
                }
                sequence.bases.push(base);
            }
        }
        if sequences.is_empty() {
            return Err("el FASTA no contiene ninguna secuencia".to_owned());
        }
        if let Some(empty) = sequences.iter().find(|sequence| sequence.bases.is_empty()) {
            let hint = if cr_only {
                "; el fichero tiene finales de línea solo CR (los de los Mac antiguos), que \
                 no se admiten: conviértelos a LF"
            } else {
                ""
            };
            return Err(format!(
                "la secuencia «{}» del FASTA está vacía{hint}",
                empty.id
            ));
        }
        Ok(Self { sequences })
    }

    /// Genera las secuencias pedidas con la composición `[A, C, G, T]`, ya
    /// comprobada y normalizada, en el ámbito de azar `reference`.
    #[must_use]
    pub fn simulate(seed: RootSeed, specs: &[(String, usize)], composition: [f64; 4]) -> Self {
        let mut rng = seed.stream("reference", &[]);
        Self::simulate_from(&mut rng, specs, composition)
    }

    fn simulate_from(
        rng: &mut impl WordSource,
        specs: &[(String, usize)],
        composition: [f64; 4],
    ) -> Self {
        let mut thresholds = [0.0; 4];
        let mut cumulative = 0.0;
        for (slot, probability) in thresholds.iter_mut().zip(composition) {
            cumulative += probability;
            *slot = cumulative;
        }
        thresholds[3] = f64::INFINITY;
        let sequences = specs
            .iter()
            .map(|(id, length)| Sequence {
                id: id.clone(),
                bases: (0..*length)
                    .map(|_| {
                        let unit = open_unit(rng);
                        let index = thresholds
                            .iter()
                            .position(|threshold| unit < *threshold)
                            .unwrap_or(3);
                        b"ACGT"[index]
                    })
                    .collect(),
            })
            .collect();
        Self { sequences }
    }

    /// Índice de una secuencia por su identificador.
    #[must_use]
    pub fn index_of(&self, id: &str) -> Option<usize> {
        self.sequences.iter().position(|sequence| sequence.id == id)
    }
}

/// Comprueba y normaliza una composición `[A, C, G, T]`: cada valor en
/// `[0, 1]` y suma a menos de 1e-9 de 1.
pub fn normalize_composition(values: [f64; 4]) -> Result<[f64; 4], String> {
    if values
        .iter()
        .any(|value| !value.is_finite() || !(0.0..=1.0).contains(value))
    {
        return Err("cada frecuencia de A, C, G y T debe estar en [0, 1]".to_owned());
    }
    let sum = neumaier_sum(values);
    if !(sum - 1.0).abs().le(&1e-9) {
        return Err(format!(
            "las frecuencias de A, C, G y T suman {sum}, no 1 (tolerancia 1e-9)"
        ));
    }
    Ok(values.map(|value| value / sum))
}

/// Escribe un registro FASTA con líneas de [`FASTA_LINE_WIDTH`] bases.
pub fn write_fasta_record(out: &mut impl Write, header: &str, bases: &[u8]) -> io::Result<()> {
    writeln!(out, ">{header}")?;
    for line in bases.chunks(FASTA_LINE_WIDTH) {
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Caso límite 1: minúsculas, N, CRLF y líneas de ancho desigual se leen
    /// igual que el FASTA limpio, con la N conservada.
    #[test]
    fn messy_fasta_reads_like_the_clean_one() {
        let clean = b">chr1\nACGTNACGTA\nCC\n>chr2 description\nGGGG\n";
        let messy = b">chr1 x\r\nacg\r\ntNa\r\ncgtaCC\r\n\r\n>chr2\r\nGgGg";
        let clean = Reference::parse_fasta(clean).unwrap();
        let messy = Reference::parse_fasta(messy).unwrap();
        assert_eq!(clean, messy);
        assert_eq!(messy.sequences[0].bases, b"ACGTNACGTACC");
        assert_eq!(messy.sequences[1].id, "chr2");
    }

    #[test]
    fn other_characters_are_rejected_with_sequence_and_position() {
        let error = Reference::parse_fasta(b">chr1\nACGT\nACRT\n").unwrap_err();
        assert!(error.contains("«chr1»"), "{error}");
        assert!(error.contains("posición 7"), "{error}");
        assert!(Reference::parse_fasta(b">a\nAC\n>a\nGT\n").is_err());
        assert!(Reference::parse_fasta(b">a\n>b\nGT\n").is_err());
        assert!(Reference::parse_fasta(b"ACGT\n").is_err());
        assert!(Reference::parse_fasta(b">a:b\nACGT\n").is_err());
    }

    /// **Caso límite 136:** una marca de orden de bytes y los finales de
    /// línea solo CR se rechazan con un mensaje que dice cuál es el problema
    /// (antes, «bases antes de la primera cabecera» y «la secuencia está
    /// vacía», que no orientaban). La pista de los CR no sale en un FASTA
    /// con una secuencia vacía de verdad, con LF o CRLF. Muere si falta
    /// cualquiera de los dos mensajes o si la pista sale siempre.
    #[test]
    fn a_byte_order_mark_and_cr_only_line_ends_are_named() {
        let error = Reference::parse_fasta(b"\xEF\xBB\xBF>chr1\nACGT\n").unwrap_err();
        assert!(error.contains("marca de orden de bytes"), "{error}");
        let error = Reference::parse_fasta(b">chr1\rACGT\rACGT\r").unwrap_err();
        assert!(error.contains("finales de línea solo CR"), "{error}");
        for empty in [&b">a\nAC\n>b\n"[..], b">a\r\nAC\r\n>b\r\n"] {
            let error = Reference::parse_fasta(empty).unwrap_err();
            assert!(error.contains("«b» del FASTA está vacía"), "{error}");
            assert!(!error.contains("CR"), "{error}");
        }
    }

    #[test]
    fn simulation_follows_the_composition_and_is_reproducible() {
        let seed = RootSeed::from_bytes([1; 32]);
        let specs = [("chr1".to_owned(), 200_000), ("chr2".to_owned(), 10)];
        let composition = normalize_composition([0.3, 0.2, 0.2, 0.3]).unwrap();
        let reference = Reference::simulate(seed, &specs, composition);
        assert_eq!(reference, Reference::simulate(seed, &specs, composition));
        assert_eq!(reference.sequences[1].bases.len(), 10);
        let bases = &reference.sequences[0].bases;
        for (base, expected) in b"ACGT".iter().zip(composition) {
            let observed = bases.iter().filter(|b| *b == base).count() as f64 / bases.len() as f64;
            assert!((observed - expected).abs() < 0.005, "{}", char::from(*base));
        }
        assert!(normalize_composition([0.3, 0.3, 0.3, 0.3]).is_err());
    }

    #[test]
    fn fasta_lines_wrap_at_sixty() {
        let mut out = Vec::new();
        write_fasta_record(&mut out, "x", &[b'A'; 125]).unwrap();
        let text = String::from_utf8(out).unwrap();
        let lengths: Vec<usize> = text.lines().map(str::len).collect();
        assert_eq!(lengths, [2, 60, 60, 5]);
    }
}
