//! **Puerta externa** de la verdad con `bcftools` y `tabix` exactamente 1.24
//! (F1-VER-06):
//!
//! 1. para cada individuo y cada copia, `bcftools consensus` con
//!    `truth.vcf.gz` reproduce byte a byte su FASTA de haplotipo;
//! 2. `bcftools norm -f reference.fa --check-ref e` no cambia ningún registro
//!    **sin microsatélite**;
//! 3. los registros **con microsatélite** (`RUS` en `INFO`), que llevan base
//!    de anclaje y tracto entero sin recortar, pasan la comprobación
//!    sustituta: `norm` los acepta, los recorta de verdad (lo cuenta la
//!    función y lo exigen las pruebas con microsatélites) y recortarlos no
//!    cambia ninguna secuencia de alelo reconstruida contra la referencia,
//!    como multiconjunto y copia a copia (caso límite 38b);
//! 4. el índice `truth.vcf.gz.tbi` responde a consultas por región;
//! 5. desde la entrega 6, **la comprobación propia** de cada copia
//!    ([`rebuild_copy`]): reconstruida desde la verdad y la referencia sin
//!    `bcftools`, con los alelos simbólicos aplicados (`<DEL>`, `<INV>`,
//!    `<DUP:TANDEM>` con su `CN`) y lo insertado por un `<INS>` como hueco de
//!    `SVLEN` bases, tiene la longitud de su haplotipo y coincide con él en
//!    todo lo demás, bordes incluidos. Con algún simbólico, `consensus` no
//!    se ejecuta (solo admite `<DEL>`) y queda esta comprobación. Desde la
//!    entrega 6b, con divergencia o duplicaciones invertidas, lo que añade un
//!    `<DUP:TANDEM>` no está en la verdad (F1-EST-07): es un hueco de
//!    longitud desconocida, y se comprueban los bordes de cada tramo entre
//!    huecos.
//!
//! Las herramientas son jueces de prueba, nunca dependencias del simulador.
//! Si faltan o no son la 1.24, la prueba falla: la integración continua las
//! instala.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::{SEED, fasta_records, read_gz, run_ok, vcf_records, workdir};
use genome_population_simulator::detection::{Criteria, Tract, detect};
use genome_population_simulator::reference::Reference;

fn tool(program: &str, args: &[&str]) -> std::process::Output {
    Command::new(program)
        .args(args)
        .output()
        .unwrap_or_else(|error| panic!("{program} must be installed (1.24): {error}"))
}

fn check_versions() {
    let bcftools = String::from_utf8(tool("bcftools", &["--version"]).stdout).unwrap();
    assert!(
        bcftools.starts_with("bcftools 1.24\n") && bcftools.contains("htslib 1.24"),
        "bcftools 1.24 is required: {bcftools}"
    );
    let tabix = String::from_utf8(tool("tabix", &["--version"]).stdout).unwrap();
    assert!(
        tabix.starts_with("tabix (htslib) 1.24\n"),
        "tabix 1.24: {tabix}"
    );
}

/// Si un registro contiene un microsatélite.
fn is_repeat(record: &str) -> bool {
    record
        .split('\t')
        .nth(7)
        .is_some_and(|info| info.split(';').any(|field| field.starts_with("RUS=")))
}

/// Las secuencias de la referencia, ya unidas.
fn reference_sequences(path: &Path) -> BTreeMap<String, Vec<u8>> {
    fasta_records(&fs::read_to_string(path).unwrap())
        .into_iter()
        .map(|(name, lines)| (name, lines.concat().into_bytes()))
        .collect()
}

/// Un registro leído: secuencia, posición base 0, `REF`, `ALT` y `GT`.
type Fields = (String, usize, Vec<u8>, Vec<Vec<u8>>, Vec<String>);

fn fields(record: &str) -> Fields {
    let f: Vec<&str> = record.split('\t').collect();
    (
        f[0].to_owned(),
        f[1].parse::<usize>().unwrap() - 1,
        f[3].as_bytes().to_vec(),
        f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
        f[9..].iter().map(|g| (*g).to_owned()).collect(),
    )
}

/// **La comprobación sustituta** de un registro de microsatélite frente a su
/// forma recortada por `bcftools norm`: el mismo contig, la misma `REF`
/// reconstruida, el mismo multiconjunto de `ALT` reconstruidos y, copia a
/// copia, el mismo alelo. Devuelve si `norm` lo cambió.
fn substitute_check(
    original: &str,
    normalized: &str,
    sequences: &BTreeMap<String, Vec<u8>>,
) -> bool {
    let (chrom, pos, reference, alternates, genotypes) = fields(original);
    let (n_chrom, n_pos, n_reference, n_alternates, n_genotypes) = fields(normalized);
    assert_eq!(chrom, n_chrom, "{original}");
    let bases = &sequences[&chrom];
    let start = pos.min(n_pos);
    let end = (pos + reference.len()).max(n_pos + n_reference.len());
    let rebuild = |at: usize, length: usize, allele: &[u8]| {
        let mut out = bases[start..at].to_vec();
        out.extend_from_slice(allele);
        out.extend_from_slice(&bases[at + length..end]);
        out
    };
    assert_eq!(
        &bases[pos..pos + reference.len()],
        reference.as_slice(),
        "{original}"
    );
    assert_eq!(
        &bases[n_pos..n_pos + n_reference.len()],
        n_reference.as_slice(),
        "{normalized}"
    );
    let all = |at: usize, reference: &[u8], alternates: &[Vec<u8>]| -> Vec<Vec<u8>> {
        std::iter::once(reference)
            .chain(alternates.iter().map(Vec::as_slice))
            .map(|allele| rebuild(at, reference.len(), allele))
            .collect()
    };
    let before = all(pos, &reference, &alternates);
    let after = all(n_pos, &n_reference, &n_alternates);
    let mut sorted_before = before[1..].to_vec();
    let mut sorted_after = after[1..].to_vec();
    sorted_before.sort();
    sorted_after.sort();
    assert_eq!(
        sorted_before, sorted_after,
        "ALT changed: {original} -> {normalized}"
    );
    assert_eq!(genotypes.len(), n_genotypes.len());
    for (gt, n_gt) in genotypes.iter().zip(&n_genotypes) {
        for (a, b) in gt.split('|').zip(n_gt.split('|')) {
            let (a, b): (usize, usize) = (a.parse().unwrap(), b.parse().unwrap());
            assert_eq!(before[a], after[b], "{original} -> {normalized}");
        }
    }
    original != normalized
}

/// **Cada registro de microsatélite, uno a uno** (hallazgo de la revisión de
/// la entrega 2: la comprobación sustituta aceptaba registros ya
/// recortados). Los tractos se recalculan con la detección de la biblioteca
/// sobre `reference.fa` y los criterios publicados en `scenario.json`. Un
/// registro con `RUS` debe contener, por cada secuencia repetida que anuncia
/// (`RN`), un tracto entero con su base de anclaje y ese motivo, en orden;
/// si es exactamente ancla y tracto, cada `ALT` lleva `RB = len(ALT) − 1` y
/// `RUC = RB / RUL`. Devuelve cuántos registros comprobó.
fn check_repeat_records(
    out: &Path,
    records: &[String],
    sequences: &BTreeMap<String, Vec<u8>>,
) -> Result<usize, String> {
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let parameters = &scenario["parameters"]["microsatellites"];
    let repeat_records: Vec<&String> = records.iter().filter(|r| is_repeat(r)).collect();
    if parameters.is_null() {
        return if repeat_records.is_empty() {
            Ok(0)
        } else {
            Err("records with RUS without [microsatellites]".to_owned())
        };
    }
    let mut min_copies = [0; 6];
    for (slot, value) in min_copies
        .iter_mut()
        .zip(parameters["min_copies"].as_array().unwrap())
    {
        *slot = value.as_u64().unwrap() as usize;
    }
    let criteria = Criteria {
        min_copies,
        max_units: parameters["max_units"].as_u64().unwrap() as usize,
    };
    let reference = Reference::parse_fasta(&fs::read(out.join("reference.fa")).unwrap()).unwrap();
    let tracts = detect(&reference, &criteria);
    for record in &repeat_records {
        let (chrom, pos, reference_allele, alternates, _) = fields(record);
        let seq = reference.index_of(&chrom).unwrap();
        let end = pos + reference_allele.len();
        let info: BTreeMap<&str, Vec<&str>> = record
            .split('\t')
            .nth(7)
            .unwrap()
            .split(';')
            .filter_map(|f| f.split_once('='))
            .map(|(k, v)| (k, v.split(',').collect()))
            .collect();
        let rn: usize = info["RN"][0].parse().unwrap();
        let motifs = &info["RUS"][..rn];
        let contained: Vec<&Tract> = tracts
            .iter()
            .filter(|t| t.seq == seq && t.start > pos && t.end <= end)
            .collect();
        let mut next = 0;
        for motif in motifs {
            match contained[next..]
                .iter()
                .position(|t| t.motif == motif.as_bytes())
            {
                Some(found) => next += found + 1,
                None => {
                    return Err(format!(
                        "the record does not hold a whole {motif} tract with its anchor: {record}"
                    ));
                }
            }
        }
        if rn == 1
            && let [tract] = contained.as_slice()
            && tract.start == pos + 1
            && tract.end == end
        {
            let unit = tract.motif.len();
            // El `*` va el último y no lleva RUS, RUL, RUC ni RB (RN=0).
            for (index, alternate) in alternates.iter().enumerate() {
                if alternate == b"*" {
                    if info["RN"][index] != "0" || index + 1 != alternates.len() {
                        return Err(format!("`*` without RN=0 or not last: {record}"));
                    }
                    continue;
                }
                let rb: usize = info["RB"][index].parse().unwrap();
                let ruc: f64 = info["RUC"][index].parse().unwrap();
                if rb != alternate.len() - 1 || ruc != rb as f64 / unit as f64 {
                    return Err(format!("wrong RB or RUC for ALT {}: {record}", index + 1));
                }
            }
        }
        assert_eq!(&sequences[&chrom][pos..end], reference_allele.as_slice());
    }
    Ok(repeat_records.len())
}

/// Lo que cuenta la puerta.
struct GateCounts {
    records: usize,
    compared: usize,
    repeats: usize,
    trimmed: usize,
    /// Cuántas veces `norm` sacó un registro antes que el anterior.
    reordered: usize,
}

/// Los registros que devuelve `norm`, por el número que la puerta escribió
/// en `ID` (y con `ID` vuelto a `.`), y los números en el orden de salida.
fn pair_by_number(normalized: &str) -> (BTreeMap<String, String>, Vec<usize>) {
    let mut by_number: BTreeMap<String, String> = BTreeMap::new();
    let mut order = Vec::new();
    for record in vcf_records(normalized) {
        let mut fields: Vec<&str> = record.split('\t').collect();
        let id = fields[2].to_owned();
        order.push(id[1..].parse::<usize>().unwrap());
        fields[2] = ".";
        assert!(
            by_number.insert(id, fields.join("\t")).is_none(),
            "{record}"
        );
    }
    (by_number, order)
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

/// Una copia reconstruida, la máscara de lo que no se sabe (lo insertado
/// por un `<INS>`) y dónde hay un hueco de longitud desconocida (lo que añade
/// un `<DUP:TANDEM>` cuya divergencia u orientación la verdad no expresa).
type Rebuilt = (Vec<u8>, Vec<bool>, Vec<usize>);

/// **Reconstrucción propia** de la copia `copy` (base 1) de la muestra de la
/// columna `column` en cada secuencia, desde los registros de la verdad y la
/// referencia, sin `bcftools`. Aplica, en orden, los registros en que la
/// copia lleva un alelo alternativo, con la semántica de `consensus`: un `*`
/// solo vale si la posición del registro cae dentro de un cambio ya aplicado
/// a la copia (si no, `consensus` escribiría el asterisco); dos cambios
/// aplicados no se pisan, salvo un cambio anclado en la base de un SNP
/// aplicado justo antes en la misma posición. Los simbólicos: `<DEL>` borra
/// hasta `END`; `<INV>` invierte y complementa hasta `END`; `<DUP:TANDEM>`
/// repite `CN − 1` veces el tramo hasta `END` tal como quedó en la copia;
/// `<INS>` pone un hueco de `SVLEN` bases (`true` en la máscara). Comprueba
/// además la regla de la verdad de que una copia sin la base nunca sale como
/// referencia frente a las deleciones estructurales (`SVTYPE=DEL`): en un
/// registro cuya posición borró una de la copia, la copia lleva `*`, nunca
/// 0. Con `opaque` (entrega 6b), lo que añade un `<DUP:TANDEM>` es un hueco
/// de longitud desconocida: con divergencia o invertido, la verdad no lo
/// expresa (F1-EST-07). Devuelve, por secuencia, la copia, la máscara de lo
/// desconocido y los huecos.
fn rebuild_copy(
    records: &[String],
    sequences: &BTreeMap<String, Vec<u8>>,
    column: usize,
    copy: usize,
    opaque: bool,
) -> Result<BTreeMap<String, Rebuilt>, String> {
    struct State {
        out: Vec<u8>,
        unknown: Vec<bool>,
        cursor: usize,
        /// Duplicaciones simbólicas: inicio en la copia, fin del tramo en la
        /// referencia, fin del tramo en la copia (cuando se sabe) y copias.
        duplications: Vec<(usize, usize, Option<usize>, usize)>,
        /// Lo que borraron con seguridad las deleciones aplicadas:
        /// estructurales y, desde la revisión de la entrega 6b, pequeñas.
        deleted: Vec<(usize, usize)>,
        /// Lo que pudo borrar una deleción pequeña que no se sabe dónde va
        /// (una de microsatélite, o un alelo que no es deleción pura):
        /// ahí valen `*` y 0.
        ambiguous: Vec<(usize, usize)>,
    }
    impl State {
        fn copy_reference(&mut self, bases: &[u8], to: usize) {
            for dup in &mut self.duplications {
                if dup.2.is_none() && (self.cursor..=to).contains(&dup.1) {
                    dup.2 = Some(self.out.len() + dup.1 - self.cursor);
                }
            }
            self.out.extend_from_slice(&bases[self.cursor..to]);
            self.unknown.resize(self.out.len(), false);
            self.cursor = to;
        }
    }
    let mut states: BTreeMap<String, State> = sequences
        .keys()
        .map(|name| {
            (
                name.clone(),
                State {
                    out: Vec::new(),
                    unknown: Vec::new(),
                    cursor: 0,
                    duplications: Vec::new(),
                    deleted: Vec::new(),
                    ambiguous: Vec::new(),
                },
            )
        })
        .collect();
    for record in records {
        let f: Vec<&str> = record.split('\t').collect();
        let allele: usize = f[9 + column]
            .split('|')
            .nth(copy - 1)
            .unwrap()
            .parse()
            .unwrap();
        let bases = &sequences[f[0]];
        let state = states.get_mut(f[0]).unwrap();
        let pos = f[1].parse::<usize>().unwrap() - 1;
        if allele == 0 {
            if state
                .deleted
                .iter()
                .any(|(start, end)| (*start..*end).contains(&pos))
            {
                return Err(format!(
                    "a copy whose deletion removed the base shows the reference: {record}"
                ));
            }
            continue;
        }
        let reference = f[3].as_bytes();
        let alternate = f[4].split(',').nth(allele - 1).unwrap().as_bytes();
        let info: BTreeMap<&str, &str> = f[7]
            .split(';')
            .filter_map(|field| field.split_once('='))
            .collect();
        let first = |key: &str| -> usize { info[key].split(',').next().unwrap().parse().unwrap() };
        if info.get("SVTYPE") == Some(&"DEL") && alternate != b"*" {
            let end = if alternate == b"<DEL>" {
                first("END")
            } else {
                pos + reference.len()
            };
            state.deleted.push((pos + 1, end));
        }
        if alternate == b"*" {
            if pos >= state.cursor {
                return Err(format!(
                    "`*` outside a change applied to the copy: {record}"
                ));
            }
            let within =
                |spans: &[(usize, usize)]| spans.iter().any(|(s, e)| (*s..*e).contains(&pos));
            if !within(&state.deleted) && !within(&state.ambiguous) {
                return Err(format!("`*` where the copy keeps the base: {record}"));
            }
            continue;
        }
        if !info.contains_key("SVTYPE") && alternate.len() < reference.len() {
            match surely_lost(reference, alternate) {
                Some(lost) if !f[7].contains("RN=") => {
                    if let (Some(first), Some(last)) = (lost.first(), lost.last()) {
                        state.deleted.push((pos + first, pos + last + 1));
                    }
                }
                _ => state.ambiguous.push((pos, pos + reference.len())),
            }
        }
        let anchored = alternate[0] == b'<' || alternate[0] == reference[0];
        // Cambio anclado en la base de un SNP aplicado justo antes.
        let shared_anchor = pos + 1 == state.cursor && anchored && !state.out.is_empty();
        if pos < state.cursor && !shared_anchor {
            return Err(format!("two applied changes overlap at {record}"));
        }
        if !shared_anchor {
            state.copy_reference(bases, pos);
        }
        if alternate[0] == b'<' {
            if !shared_anchor {
                state.copy_reference(bases, pos + 1);
            }
            let end = first("END");
            match alternate {
                b"<DEL>" => state.cursor = end,
                b"<INV>" => {
                    state.out.extend(reverse_complement(&bases[pos + 1..end]));
                    state.unknown.resize(state.out.len(), false);
                    state.cursor = end;
                }
                b"<INS>" => {
                    let length = first("SVLEN");
                    state.out.extend(std::iter::repeat_n(b'?', length));
                    state.unknown.resize(state.out.len(), true);
                }
                b"<DUP:TANDEM>" => {
                    let copies = first("CN");
                    state
                        .duplications
                        .push((state.out.len(), end, None, copies));
                }
                other => return Err(format!("unknown symbolic allele {other:?}")),
            }
        } else if shared_anchor {
            state.out.extend_from_slice(&alternate[1..]);
            state.unknown.resize(state.out.len(), false);
            state.cursor = pos + reference.len();
        } else {
            state.out.extend_from_slice(alternate);
            state.unknown.resize(state.out.len(), false);
            state.cursor = pos + reference.len();
        }
    }
    let mut rebuilt = BTreeMap::new();
    for (name, mut state) in states {
        let bases = &sequences[&name];
        state.copy_reference(bases, bases.len());
        let mut duplications = state.duplications;
        duplications.sort_unstable_by_key(|dup| std::cmp::Reverse(dup.0));
        if opaque {
            let mut gaps: Vec<usize> = duplications.iter().map(|dup| dup.0).collect();
            gaps.reverse();
            rebuilt.insert(name, (state.out, state.unknown, gaps));
            continue;
        }
        for (start, _, end, copies) in duplications {
            let end = end.ok_or("a duplication without its end")?;
            let body = state.out[start..end].to_vec();
            let mask = state.unknown[start..end].to_vec();
            for _ in 1..copies {
                state.out.splice(start..start, body.iter().copied());
                state.unknown.splice(start..start, mask.iter().copied());
            }
        }
        rebuilt.insert(name, (state.out, state.unknown, Vec::new()));
    }
    Ok(rebuilt)
}

/// **Compara una copia reconstruida con su haplotipo**: sin huecos de
/// longitud desconocida, misma longitud y las mismas bases salvo lo
/// desconocido. Con huecos (entrega 6b), cada tramo entre ellos debe
/// aparecer en orden: el primero al principio del haplotipo, el último al
/// final y los de en medio en la primera posición en que encajan tras el
/// anterior; así se comprueban los bordes de cada hueco.
fn compare_rebuilt(haplotype: &[u8], rebuilt: &Rebuilt) -> Result<(), String> {
    let (bases, unknown, gaps) = rebuilt;
    let fits = |at: usize, from: usize, to: usize| {
        at + (to - from) <= haplotype.len()
            && (from..to).all(|i| unknown[i] || bases[i] == haplotype[at + i - from])
    };
    if gaps.is_empty() {
        if haplotype.len() != bases.len() {
            return Err(format!(
                "length: {} rebuilt, {} in the haplotype",
                bases.len(),
                haplotype.len()
            ));
        }
        return match (0..bases.len()).find(|&i| !unknown[i] && bases[i] != haplotype[i]) {
            Some(i) => Err(format!("first difference at {i}")),
            None => Ok(()),
        };
    }
    let mut bounds = vec![0];
    bounds.extend(gaps);
    bounds.push(bases.len());
    let pieces: Vec<(usize, usize)> = bounds.windows(2).map(|w| (w[0], w[1])).collect();
    let (first, last) = (pieces[0], pieces[pieces.len() - 1]);
    if !fits(0, first.0, first.1) {
        return Err("the first piece is not at the start".to_owned());
    }
    let mut cursor = first.1 - first.0;
    for &(from, to) in &pieces[1..pieces.len() - 1] {
        let length = to - from;
        let at = (cursor..=haplotype.len().saturating_sub(length))
            .find(|&at| fits(at, from, to))
            .ok_or_else(|| format!("the piece {from}..{to} is not after {cursor}"))?;
        cursor = at + length;
    }
    let length = last.1 - last.0;
    match haplotype.len().checked_sub(length) {
        Some(at) if at >= cursor && fits(at, last.0, last.1) => Ok(()),
        _ => Err("the last piece is not at the end".to_owned()),
    }
}

/// **Lo que pierde con seguridad** una copia con el alelo `alternate` en un
/// registro de `reference` (posiciones relativas a la `POS`): si el alelo
/// es una deleción pura, lo que borran todas las colocaciones posibles del
/// borrado dentro de `REF`, probándolas una a una; `None` si no es una
/// deleción pura. Es el criterio del juez de la revisión de la entrega 6b,
/// escrito aquí sin mirar el del programa.
fn surely_lost(reference: &[u8], alternate: &[u8]) -> Option<Vec<usize>> {
    let deleted = reference.len().checked_sub(alternate.len())?;
    let mut sure: Option<Vec<usize>> = None;
    for at in 0..=reference.len() - deleted {
        if [&reference[..at], &reference[at + deleted..]].concat() == alternate {
            let here: Vec<usize> = (at..at + deleted).collect();
            sure = Some(match sure {
                None => here,
                Some(before) => before.into_iter().filter(|p| here.contains(p)).collect(),
            });
        }
    }
    sure
}

/// Las comprobaciones sobre una salida. Devuelve cuántos registros, cuántas
/// comparaciones de haplotipo, cuántos registros de microsatélite, cuántos
/// de ellos recortó `norm` y cuántas veces los reordenó.
fn gate(out: &Path, ploidy: usize) -> GateCounts {
    gate_with(out, ploidy, false)
}

/// [`gate`] con la comprobación propia en modo `opaque` (ver
/// [`rebuild_copy`]).
fn gate_with(out: &Path, ploidy: usize, opaque: bool) -> GateCounts {
    let truth = out.join("truth.vcf.gz");
    let reference = out.join("reference.fa");
    let truth_text = read_gz(&truth);
    let records = vcf_records(&truth_text);
    let sequences = reference_sequences(&reference);

    // Cada registro lleva su número en `ID` antes de `norm`, que puede
    // reordenarlos; se emparejan por él.
    let numbered = out.join("numbered.vcf");
    let mut numbered_text = String::new();
    let mut number = 0;
    for line in truth_text.lines() {
        if line.starts_with('#') {
            numbered_text.push_str(line);
        } else {
            let mut fields: Vec<&str> = line.split('\t').collect();
            let id = format!("r{number}");
            number += 1;
            fields[2] = &id;
            numbered_text.push_str(&fields.join("\t"));
        }
        numbered_text.push('\n');
    }
    fs::write(&numbered, numbered_text).unwrap();
    let normalized = out.join("normalized.vcf");
    let norm = tool(
        "bcftools",
        &[
            "norm",
            "-f",
            reference.to_str().unwrap(),
            "--check-ref",
            "e",
            "-Ov",
            "-o",
            normalized.to_str().unwrap(),
            numbered.to_str().unwrap(),
        ],
    );
    assert!(
        norm.status.success(),
        "{}",
        String::from_utf8_lossy(&norm.stderr)
    );
    let (by_number, order) = pair_by_number(&fs::read_to_string(&normalized).unwrap());
    assert_eq!(by_number.len(), records.len());
    let (mut repeats, mut trimmed) = (0, 0);
    for (number, original) in records.iter().enumerate() {
        let normalized = &by_number[&format!("r{number}")];
        if is_repeat(original) {
            repeats += 1;
            trimmed += usize::from(substitute_check(original, normalized, &sequences));
        } else {
            assert_eq!(original, normalized, "bcftools norm changed a record");
        }
    }
    fs::remove_file(&numbered).unwrap();
    fs::remove_file(&normalized).unwrap();
    check_repeat_records(out, &records, &sequences).unwrap();

    let samples: Vec<String> = truth_text
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .unwrap()
        .split('\t')
        .skip(9)
        .map(str::to_owned)
        .collect();
    let mut compared = 0;
    let symbolic = records
        .iter()
        .any(|record| record.split('\t').nth(4).unwrap().contains('<'));
    for (column, sample) in samples.iter().enumerate() {
        let haplotypes = fasta_records(
            &fs::read_to_string(out.join("haplotypes").join(format!("{sample}.fa"))).unwrap(),
        );
        for copy in 1..=ploidy {
            let rebuilt = rebuild_copy(&records, &sequences, column, copy, opaque).unwrap();
            for (sequence, copy_rebuilt) in &rebuilt {
                let haplotype = haplotypes[&format!("{sample}#{copy}#{sequence}")].concat();
                if let Err(error) = compare_rebuilt(haplotype.as_bytes(), copy_rebuilt) {
                    panic!("{sample} copy {copy} {sequence}: {error}");
                }
            }
            if symbolic {
                compared += rebuilt.len();
                continue;
            }
            let consensus = tool(
                "bcftools",
                &[
                    "consensus",
                    "-f",
                    reference.to_str().unwrap(),
                    "-s",
                    sample,
                    "-H",
                    &copy.to_string(),
                    truth.to_str().unwrap(),
                ],
            );
            assert!(
                consensus.status.success(),
                "{}",
                String::from_utf8_lossy(&consensus.stderr)
            );
            let consensus = fasta_records(&String::from_utf8(consensus.stdout).unwrap());
            assert!(!consensus.is_empty());
            for (sequence, lines) in consensus {
                assert_eq!(
                    haplotypes[&format!("{sample}#{copy}#{sequence}")],
                    lines,
                    "{sample} copy {copy} {sequence}"
                );
                compared += 1;
            }
        }
    }

    for sequence in sequences.keys() {
        let region = tool("tabix", &[truth.to_str().unwrap(), sequence]);
        assert!(region.status.success());
        let expected = records
            .iter()
            .filter(|record| record.split('\t').next() == Some(sequence.as_str()))
            .count();
        assert_eq!(
            String::from_utf8(region.stdout).unwrap().lines().count(),
            expected,
            "tabix region {sequence}"
        );
    }
    GateCounts {
        records: records.len(),
        compared,
        repeats,
        trimmed,
        reordered: order.windows(2).filter(|pair| pair[0] > pair[1]).count(),
    }
}

/// **La puerta externa con descendientes** (V3-VAL-17, entregas 26 y 27):
/// con el fixture saturado de los cruces (registros fundidos que se anulan,
/// *indels* sin normalizar y una cola de SNP seguidos), `bcftools norm
/// --check-ref e` no cambia ningún registro y `bcftools consensus` de cada
/// copia de los parentales, de las plantas F1, de los parentales
/// purificados y de los descendientes de una F1, una F2, dos retrocruces,
/// una RIL y dos DH reproduce su FASTA de haplotipo.
#[test]
fn crosses_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_crosses");
    let head = common::crosses::saturated(&dir);
    fs::write(
        dir.join("config.toml"),
        format!(
            "{head}{}[output]\nhaplotypes = true\n",
            common::crosses::SATURATED_CROSSES
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let counts = gate(&out, 2);
    // Los 2 parentales y los 58 individuos de los cruces, dos copias y dos
    // secuencias cada uno.
    let members = common::crosses::saturated_members().len();
    assert_eq!(members, 58);
    assert_eq!(counts.compared, (2 + members) * 2 * 2);
    assert!(counts.records > 2000, "{}", counts.records);
}

/// **La puerta externa con estructurales y microsatélites heredados**
/// (V3-VAL-17, entrega 28): con el fixture escrito a mano, explícito (todo lo
/// expresa la verdad: `bcftools consensus` de cada copia de los parentales y
/// de los descendientes de todos los diseños reproduce su FASTA) y con
/// simbólicos y divergencia (la comprobación propia, con lo que inserta cada
/// uno como hueco), y con un escenario sorteado denso. `bcftools norm
/// --check-ref e` no cambia ningún registro.
#[test]
fn inherited_structurals_pass_the_external_gate() {
    use common::crosses::{cross, dense_inherited, inherited_crosses, inherited_fixture};
    check_versions();
    let rate = "recombination_rate = 1e-4";
    for (name, opaque, members) in [
        ("explicit", false, 4 + 13 + 6 + 7 + 7 + 8 + 6),
        ("symbolic", true, 4 + 13 + 6 + 7 + 7 + 8 + 6),
        ("dense", false, 6 + 9),
    ] {
        let dir = workdir(&format!("gate_crosses_structural_{name}"));
        let (head, crosses, parents) = if name == "dense" {
            let crosses = [cross("X", "f1", 6, rate, ""), cross("F", "f2", 8, rate, "")];
            (dense_inherited('6'), crosses.concat(), 4)
        } else {
            (inherited_fixture(&dir, opaque), inherited_crosses(), 2)
        };
        let config = format!("{head}{crosses}[output]\nhaplotypes = true\n");
        fs::write(dir.join("config.toml"), config).unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 2);
        let counts = gate_with(&out, 2, opaque);
        assert_eq!(counts.compared, (parents + members) * 2 * 2, "{name}");
        assert!(counts.repeats > 0, "{name}");
        let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
        let of_structurals = records
            .iter()
            .filter(|record| record.contains("\tSVTYPE="))
            .count();
        assert!(of_structurals >= 8, "{name}: {of_structurals}");
        // Con un solo registro simbólico, `gate_with` no pasa `bcftools
        // consensus`: solo puede haberlos en el caso simbólico.
        let symbolic = records
            .iter()
            .any(|record| record.split('\t').nth(4).unwrap().contains('<'));
        assert_eq!(symbolic, opaque, "{name}");
    }
}

/// Referencia suministrada con N sueltas y en tramos, minúsculas y dos
/// secuencias, y una matriz densa de SNP e *indels* en dos poblaciones (una
/// con endogamia): muchos loci compuestos y registros fundidos.
#[test]
fn dense_generated_matrix_passes_the_external_gate() {
    check_versions();
    let dir = workdir("gate_dense");
    let mut fasta = String::from(">chrA\n");
    let mut state = 12345_u64;
    for index in 0..12_000 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let base = if (5000..5040).contains(&index) || index % 997 == 0 {
            'n'
        } else {
            // Tiras de bases repetidas para que haya alineamientos.
            ['A', 'A', 'C', 'G', 'T', 'T'][(state >> 61) as usize % 6]
        };
        fasta.push(base);
        if index % 70 == 69 {
            fasta.push('\n');
        }
    }
    fasta.push_str("\n>chrB\nACGTTTTTGCA\nNNACGGGGGCATCAGTCAGTTTTACGA\n");
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            snps = 900
            indels = 700
            [[populations]]
            id = "P1"
            size = 6
            frequencies = {{ model = "uniform", min = 0.05, max = 0.6 }}
            [[populations]]
            id = "P2"
            size = 5
            inbreeding = 0.4
            frequencies = {{ model = "spectrum", components = [{{ fixed = 0.5, weight = 1 }}, {{ min = 0.01, max = 0.3, weight = 2, log = true }}] }}
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 4);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 2);
    assert_eq!(repeats, 0);
    assert!(records > 1000, "{records}");
    assert_eq!(compared, 11 * 2 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        scenario["counts"]["vcf_fused_records"].as_u64().unwrap() > 20,
        "{scenario}"
    );
}

/// Haploides, triploides y de ploidía alta (6 y 10): el `GT` lleva tantas copias como la ploidía.
#[test]
fn other_ploidies_pass_the_external_gate() {
    check_versions();
    for ploidy in [1, 3, 6, 10] {
        let dir = workdir(&format!("gate_ploidy_{ploidy}"));
        fs::write(
            dir.join("config.toml"),
            format!(
                r#"
                seed = "{SEED}"
                ploidy = {ploidy}
                [reference]
                composition = {{ A = 0.4, C = 0.1, G = 0.1, T = 0.4 }}
                sequences = [{{ id = "c1", length = 8000 }}, {{ id = "c2", length = 300 }}]
                [snvs]
                snp_density = 0.03
                indel_density = 0.03
                [[populations]]
                id = "P"
                size = 4
                frequencies = {{ model = "uniform", min = 0.1, max = 0.9 }}
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 2);
        let GateCounts {
            records, compared, ..
        } = gate(&out, ploidy);
        assert!(records > 200, "{records}");
        assert_eq!(compared, 4 * ploidy * 2);
    }
}

/// Caso límite 18 de punta a punta: con frecuencia 1, todas las copias
/// llevan la inserción `399 G>GCCA` y la deleción `400 TACGGA>T`, que desde
/// la versión 0.6.0 salen en dos registros, tal cual; `bcftools` los acepta
/// sin cambiarlos y `consensus` reproduce cada copia. Muere si se repone la
/// regla de la 0.5.3, que los juntaba en `400 TACGGA>CCAT`.
#[test]
fn insertion_before_a_deletion_anchor_passes_the_external_gate() {
    check_versions();
    let dir = workdir("gate_dt066");
    let mut bases = "C".repeat(398);
    bases.push_str("GTACGGACTTGACCA");
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("sites.tsv"),
        "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
         chr1\t399\tG\tGCCA\tP1\t1\n\
         chr1\t400\tTACGGA\tT\tP1\t1\n\
         chr1\t408\tT\tA\tP1\t0.5\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            tsv = "sites.tsv"
            [[populations]]
            id = "P1"
            size = 3
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(
        records[..2],
        [
            "chr1\t399\t.\tG\tGCCA\t.\tPASS\t.\tGT\t1|1\t1|1\t1|1",
            "chr1\t400\t.\tTACGGA\tT\t.\tPASS\t.\tGT\t1|1\t1|1\t1|1"
        ],
        "{records:?}"
    );
    gate(&out, 2);
}

/// Cuántos alelos alternativos lleva cada muestra en cada posición de la
/// verdad **atomizada** por `bcftools norm -a -m-` (sin contar `0`, `.` ni
/// `*`), con las posiciones en que alguna muestra pasa de `ploidy`.
fn atomized_excess(out: &Path, ploidy: usize) -> (String, Vec<String>) {
    let output = tool(
        "bcftools",
        &[
            "norm",
            "-a",
            "-m-",
            "-f",
            out.join("reference.fa").to_str().unwrap(),
            out.join("truth.vcf.gz").to_str().unwrap(),
        ],
    );
    assert!(output.status.success(), "{output:?}");
    let atomized = String::from_utf8(output.stdout).unwrap();
    let mut carried: BTreeMap<(String, usize, usize), usize> = BTreeMap::new();
    for record in vcf_records(&atomized) {
        let f: Vec<&str> = record.split('\t').collect();
        let alternates: Vec<&str> = f[4].split(',').collect();
        for (sample, genotype) in f[9..].iter().enumerate() {
            let count = genotype
                .split('|')
                .filter_map(|allele| allele.parse::<usize>().ok())
                .filter(|&allele| allele > 0 && alternates[allele - 1] != "*")
                .count();
            *carried
                .entry((f[0].to_owned(), f[1].parse().unwrap(), sample))
                .or_default() += count;
        }
    }
    let excess = carried
        .into_iter()
        .filter(|(_, count)| *count > ploidy)
        .map(|((chrom, pos, sample), count)| format!("{chrom}:{pos} muestra {sample}: {count}"))
        .collect();
    (atomized, excess)
}

/// **Petición 2 del estudio de evaluación** (caso límite 18, versión 0.6.0):
/// el caso del informe, rehecho con cambios por copia. `S1` copia 1 lleva la
/// inserción `100 G>GCC`; `S2` copia 1, la misma inserción y `101 T>TA`;
/// `S2` copia 2, solo `101 T>TA`. Hasta la versión 0.5.3 salían fundidos en
/// `101 T>CCT,CCTA,TA` con `1|0` y `2|3`, y la verdad atomizada con
/// `bcftools norm -a -m-` daba en la 101 un `T>C` que ninguna copia lleva y
/// tres alelos alternativos a `S2`, diploide. Ahora salen `100 G>GCC` y
/// `101 T>TA`, la atomización no los cambia, ninguna muestra pasa de su
/// ploidía en ninguna posición y la puerta externa pasa. Muere si se repone
/// la regla de la 0.5.3, por el exceso (se comprueba antes que los
/// registros).
#[test]
fn the_atomized_truth_gives_no_sample_more_alternates_than_its_ploidy() {
    check_versions();
    let dir = workdir("gate_atomized");
    let mut bases = common::lcg_bases(300, 2);
    bases[98..103].copy_from_slice(b"AGTCA");
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         S1\t1\tchr1\t100\tG\tGCC\n\
         S2\t1\tchr1\t100\tG\tGCC\n\
         S2\t1\tchr1\t101\tT\tTA\n\
         S2\t2\tchr1\t101\tT\tTA\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["S1", "S2"]
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    // Primero el exceso, para que la regla vieja muera por él.
    let (atomized, excess) = atomized_excess(&out, 2);
    assert!(excess.is_empty(), "{excess:?}\n{atomized}");
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(
        records,
        [
            "chr1\t100\t.\tG\tGCC\t.\tPASS\t.\tGT\t1|0\t1|0",
            "chr1\t101\t.\tT\tTA\t.\tPASS\t.\tGT\t0|0\t1|1"
        ]
    );
    assert_eq!(vcf_records(&atomized), records);
    gate(&out, 2);
}

/// Un escenario en `dir` sobre `reference`, con la semilla y la ploidía y
/// lo que va tras la referencia (`config`), ejecutado: los registros de la
/// verdad y `scenario.json`. La puerta externa pasa y, con `atomize`, la
/// verdad atomizada no da a ninguna muestra más alternativos que su ploidía
/// (no se pide con un registro de microsatélite: sin normalizar, `norm -a`
/// parte un alelo con un SNP o una inserción y unidades de más en varios
/// cambios en la misma posición).
fn cancelling_scenario(
    dir: &Path,
    reference: &str,
    (seed, ploidy): (&str, usize),
    config: &str,
    atomize: bool,
) -> (Vec<String>, serde_json::Value) {
    fs::write(dir.join("ref.fa"), format!(">chr1\n{reference}\n")).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{seed}\"\nploidy = {ploidy}\n[reference]\nfasta = \"ref.fa\"\n{config}\n\
             [output]\nhaplotypes = true\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    if atomize {
        let (atomized, excess) = atomized_excess(&out, ploidy);
        assert!(excess.is_empty(), "{excess:?}\n{atomized}");
    }
    gate(&out, ploidy);
    let scenario =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    (vcf_records(&read_gz(&out.join("truth.vcf.gz"))), scenario)
}

/// **Registros contiguos que se anulan en una copia** (caso límite 18,
/// regla decidida por el responsable el 05/12/2026 y ampliada el mismo día,
/// opción A′; hallazgos M-1 y M-2 de la revisión de la entrega 13). Se
/// funden dos registros contiguos, acabe el primero en una inserción o no,
/// si alguna copia que lleva alelo en los dos queda en el fundido como la
/// referencia: queda como copia nula.
///
/// - Forma 2 (caso `c1` de la revisión): `A` copia 1 lleva `11 A>ATG` y el
///   `TGT>T` de la 12, que juntos son la referencia; `B` copia 1, `TGT>TGA`.
///   Salen `5 C>A` y `14 T>A`, con una copia nula de lo suministrado.
/// - Forma 3 (caso `c2`): `A` copia 1 lleva `11 A>ATG`, `12 TGTG>T` y
///   `12 T>TG` (combinados en la 12, que su grupo empieza en la base
///   siguiente a la inserción); `B` copia 1, `15 G>A`. Sale solo `15 G>A`.
/// - Lo generado y lo privado delante de un microsatélite (caso
///   `tiny-42569` de la revisión, triploide): `S0` copia 2 lleva la
///   inserción `7 A>AT` y en el tracto de la 8 una T menos. Salen en un
///   registro de microsatélite, `7 ATTTTTTTTT`, y la copia cuenta en
///   `counts.microsatellites.net_null_copies`.
/// - La anulación al revés, con la forma 2 (el caso `sup3-1995` del estudio
///   de evaluación, reducido): `A` copia 1 lleva `11 ATC>A` y el `TCT` de
///   `14 T>C,TCT`, que juntos son la referencia; `B` copia 1, el `C`, que
///   deja la inserción sin alinear. El primero acaba en una deleción. Salen
///   `5 C>A` y `14 T>C`, con una copia nula de lo suministrado.
///
/// Las salidas en la 0.5.3 eran las mismas salvo la tercera y la cuarta,
/// que daban dos registros que se anulan (deuda previa). Mueren todas sin
/// la regla, y la cuarta si la regla vuelve a exigir que el primero acabe
/// en una inserción.
#[test]
fn contiguous_records_that_cancel_in_a_copy_are_fused() {
    check_versions();
    let reference = "GCATCGACGTATGTGCAGCTAGGCATCC";
    let samples = "[[populations]]\nid = \"P\"\nindividual_ids = [\"A\", \"B\"]";
    let dir = workdir("gate_cancelling_form_2");
    fs::write(
        dir.join("genotypes.vcf"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
         chr1\t5\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n\
         chr1\t11\t.\tA\tATG\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr1\t12\t.\tTGT\tT,TGA\t.\t.\t.\tGT\t1|0\t2|0\n",
    )
    .unwrap();
    let config = format!("[snvs]\ngenotypes = \"genotypes.vcf\"\n{samples}");
    let (records, scenario) = cancelling_scenario(&dir, reference, (SEED, 2), &config, true);
    assert_eq!(
        records,
        [
            "chr1\t5\t.\tC\tA\t.\tPASS\t.\tGT\t0|1\t0|0",
            "chr1\t14\t.\tT\tA\t.\tPASS\t.\tGT\t0|0\t1|0"
        ]
    );
    assert_eq!(scenario["counts"]["supplied"]["net_null_copies"], 1);

    let dir = workdir("gate_cancelling_form_3");
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         A\t1\tchr1\t11\tA\tATG\n\
         A\t1\tchr1\t12\tTGTG\tT\n\
         A\t1\tchr1\t12\tT\tTG\n\
         B\t1\tchr1\t15\tG\tA\n",
    )
    .unwrap();
    let config = format!("[snvs]\nchanges = \"changes.tsv\"\n{samples}");
    let (records, scenario) = cancelling_scenario(&dir, reference, (SEED, 2), &config, true);
    assert_eq!(records, ["chr1\t15\t.\tG\tA\t.\tPASS\t.\tGT\t0|0\t1|0"]);
    assert_eq!(scenario["counts"]["supplied"]["net_null_copies"], 1);

    let dir = workdir("gate_cancelling_repeat");
    let seed = "5a7c02e22a3003e6e7de353f1de6420a52e06e6b3df62de0363a31e01db8e910";
    let config = "[snvs]\nsnps = 3\nindels = 3\nmax_indel_length = 1\ninsertion_fraction = 0.34\n\
                  [[populations]]\nid = \"P\"\nindividual_ids = [\"S0\", \"S1\", \"S2\"]\n\
                  frequencies = { model = \"uniform\", min = 0.1, max = 0.9 }\n\
                  [microsatellites]\nmean_steps = 2.0\nmin_copies = [5, 3, 3, 3, 3, 3]\n\
                  [private]\nsnp_mean = 1.0\nindel_mean = 1.0\nmax_extra_carriers = 1";
    let (records, scenario) = cancelling_scenario(
        &dir,
        "TGATATATTTTTTTTTCCGCCCCCCCC",
        (seed, 3),
        config,
        false,
    );
    let record = records
        .iter()
        .find(|record| record.starts_with("chr1\t7\t"))
        .unwrap();
    assert!(
        record.starts_with("chr1\t7\t.\tATTTTTTTTT\t") && record.contains("RN=1,"),
        "{records:#?}"
    );
    assert!(record.ends_with("\t1|0|3\t2|4|6\t1|5|3"), "{record}");
    assert!(!records.iter().any(|record| record.starts_with("chr1\t8\t")));
    assert_eq!(scenario["counts"]["microsatellites"]["net_null_copies"], 1);

    let dir = workdir("gate_cancelling_reverse");
    fs::write(
        dir.join("genotypes.vcf"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
         chr1\t5\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n\
         chr1\t11\t.\tATC\tA\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr1\t14\t.\tT\tC,TCT\t.\t.\t.\tGT\t2|0\t1|0\n",
    )
    .unwrap();
    let config = format!("[snvs]\ngenotypes = \"genotypes.vcf\"\n{samples}");
    let (records, scenario) = cancelling_scenario(
        &dir,
        "GCATCGACGGATCTCAGGTACGTTAGCCA",
        (SEED, 2),
        &config,
        true,
    );
    assert_eq!(
        records,
        [
            "chr1\t5\t.\tC\tA\t.\tPASS\t.\tGT\t0|1\t0|0",
            "chr1\t14\t.\tT\tC\t.\tPASS\t.\tGT\t0|0\t1|0"
        ]
    );
    assert_eq!(scenario["counts"]["supplied"]["net_null_copies"], 1);
}

/// **La guarda de la regla de los registros que se anulan** (decidida por el
/// responsable el 05/12/2026, opción 1), de punta a punta: un escenario
/// triploide de lo generado y lo privado sobre `TGATATATTTTTTTTTCC…`
/// (encontrado por búsqueda de semillas, la 16196) con la deleción
/// estructural explícita de 51 pb anclada en la 8, el ancla del tracto de
/// T, en la copia 1 de `S0`. Esa copia lleva la inserción generada
/// `7 A>AT`, que el envoltorio de la deleción no alcanza (no se une con el
/// microsatélite pegado detrás), y la copia 1 de `S1` lleva la misma
/// inserción y una T menos en el tracto. Sin la guarda, la regla fundía la
/// inserción con el registro del microsatélite y `gps run` se detenía con
/// «defecto interno»; con ella salen separados, como en la 0.5.3, y la
/// puerta externa pasa. Muere si se quita la guarda.
#[test]
fn the_cancelling_rule_does_not_fuse_into_a_structural_footprint() {
    check_versions();
    let dir = workdir("gate_cancelling_guard");
    fs::write(
        dir.join("ref.fa"),
        ">chr1\nTGATATATTTTTTTTTCCCCCAGACAGAGTCAGACAGCGTGCGCCTGACCGCCAGAGTCGCTCGGCGACTCTCAGTGGGTCAGGCGCTGACTGACTCT\n",
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\tsource_position\torientation\n\
         S0\t1\tchr1\t8\tDEL\t51\t.\t.\t.\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        r#"
        seed = "4cb7809c8fe9ed02c711cb0ea8129a3a38252e1df766021e703d66c3e58e2acd"
        ploidy = 3
        [reference]
        fasta = "ref.fa"
        [snvs]
        snps = 6
        indels = 3
        max_indel_length = 1
        insertion_fraction = 0.9
        [[populations]]
        id = "P"
        individual_ids = ["S0", "S1", "S2"]
        frequencies = { model = "uniform", min = 0.1, max = 0.9 }
        [microsatellites]
        mean_steps = 2.0
        min_copies = [5, 3, 3, 3, 3, 3]
        [private]
        snp_mean = 1.0
        indel_mean = 3.0
        max_extra_carriers = 1
        [structural]
        list = "sv.tsv"
        [output]
        haplotypes = true
        "#,
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert!(
        records.contains(&"chr1\t7\t.\tA\tAT\t.\tPASS\t.\tGT\t1|0|0\t1|0|0\t0|0|0".to_owned()),
        "{records:#?}"
    );
    assert!(
        records
            .iter()
            .any(|record| record.starts_with("chr1\t8\t.\tTTTTTTTTTCCCCC\t")),
        "{records:#?}"
    );
    gate(&out, 3);
}

/// Microsatélites plantados en la referencia simulada, con una matriz densa
/// (muchos SNV absorbidos en tractos), dos poblaciones (una con endogamia) y
/// ploidías 2 y 3: la puerta entera pasa, hay registros de microsatélite y
/// `bcftools norm` recorta de verdad alguno (caso límite 38b).
#[test]
fn planted_microsatellites_pass_the_external_gate() {
    check_versions();
    for ploidy in [2, 3] {
        let dir = workdir(&format!("gate_planted_{ploidy}"));
        let inbreeding = if ploidy == 2 { 0.5 } else { 0.0 };
        fs::write(
            dir.join("config.toml"),
            format!(
                r#"
                seed = "{SEED}"
                ploidy = {ploidy}
                [reference]
                composition = {{ A = 0.35, C = 0.15, G = 0.15, T = 0.35 }}
                sequences = [{{ id = "c1", length = 40000 }}, {{ id = "c2", length = 3000 }}]
                [snvs]
                snp_density = 0.03
                indel_density = 0.005
                [[populations]]
                id = "P1"
                size = 5
                frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
                [[populations]]
                id = "P2"
                size = 4
                inbreeding = {inbreeding}
                frequencies = {{ model = "uniform", min = 0.1, max = 0.4 }}
                [microsatellites]
                mean_steps = 2.0
                expansion_bias = 0.4
                [[microsatellites.planted]]
                motif = "A"
                per_mb = 600
                mean_extra_copies = 3.0
                [[microsatellites.planted]]
                motif = "CA"
                per_mb = 400
                mean_extra_copies = 4.0
                [[microsatellites.planted]]
                motif = "AAT"
                per_mb = 200
                mean_extra_copies = 2.0
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 3);
        let GateCounts {
            records,
            compared,
            repeats,
            trimmed,
            ..
        } = gate(&out, ploidy);
        assert!(records > 500, "{records}");
        assert_eq!(compared, 9 * ploidy * 2);
        assert!(repeats > 30, "{repeats}");
        assert!(trimmed > 20, "{trimmed} of {repeats}");
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let counts = &scenario["counts"]["microsatellites"];
        assert!(counts["absorbed_sites"].as_u64().unwrap() > 5, "{counts}");
        assert_eq!(counts["vcf_records"], repeats);
    }
}

/// Una referencia escrita a mano con los casos límite de microsatélites, de
/// punta a punta y frente a `bcftools`:
///
/// - casos 29 y 30: `(CA)×10 A×12`, dos microsatélites pegados que comparten
///   frontera; cuando una copia cambia el izquierdo salen en **un registro**
///   con dos secuencias repetidas por alelo (`RN=2`);
/// - caso 27: la inserción `G>GT` en la base de anclaje de un `(CA)×10` se
///   absorbe y su alelo se anota `RUC=10.5;RB=21`;
/// - caso 24: una deleción anclada en la última base de un `(AAT)×6` no lo
///   toca: sale fundida con él, sin rechazar nada;
/// - caso 26: un SNV dentro de un `(GT)×8` es un alelo más del microsatélite;
/// - un SNV en la base de anclaje de un `A×10`: no lo toca y sale fundido;
/// - caso 22: un `A×12` pegado a una N no es microsatélite: no hay registro.
#[test]
fn hand_written_microsatellite_cases_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_repeat_cases");
    let pieces = [
        "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTC", // 1-36
        "G",                                    // 37
        &"CA".repeat(10),                       // 38-57
        &"A".repeat(12),                        // 58-69
        "GTCGATCGTAGCTAGCATGCTAGCTGATCGTAGCTG", // 70-105
        &"CA".repeat(10),                       // 106-125, ancla G en 105
        "TCGATCGATGCTAGCTAGCATGCTAGCTAGCATGCG", // 126-161
        &"AAT".repeat(6),                       // 162-179
        "GCTAGCATCGATCGTAGCTAGCATCGATGCTAGCTC", // 180-215
        &"GT".repeat(8),                        // 216-231
        "CGATCGATCGTAGCTAGCATGCATGCTAGCTAGCTC", // 232-267
        &"A".repeat(10),                        // 268-277, ancla C en 267
        "GCATGCTAGCTAGCATCGATCGTAGCTAGCATGCTA", // 278-313
        "N",                                    // 314
        &"A".repeat(12),                        // 315-326
        "CGATCGTAGCTAGCATGCTAGCATCGATCGTAGCTAGCATGCTAGCATCGATC",
    ];
    let bases: String = pieces.concat();
    assert_eq!(&bases[104..105], "G");
    assert_eq!(&bases[266..267], "C");
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("sites.tsv"),
        "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
         chr1\t105\tG\tGT\tP1\t0.4\n\
         chr1\t179\tTG\tT\tP1\t0.5\n\
         chr1\t222\tG\tC\tP1\t0.4\n\
         chr1\t267\tC\tT\tP1\t0.5\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            tsv = "sites.tsv"
            [[populations]]
            id = "P1"
            size = 12
            [microsatellites]
            mean_steps = 3.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let at = |pos: usize| {
        records
            .iter()
            .find(|r| r.split('\t').nth(1) == Some(pos.to_string().as_str()))
            .unwrap_or_else(|| panic!("no record at {pos}: {records:#?}"))
    };
    // Casos 29 y 30: un registro desde el ancla del (CA)×10 que cubre los dos.
    let fused = at(37);
    let fields: Vec<&str> = fused.split('\t').collect();
    assert_eq!(fields[3], &bases[36..69], "{fused}");
    assert!(fields[7].starts_with("RN=2,"), "{fused}");
    assert!(fields[7].contains("RUS=CA,A,"), "{fused}");
    // Caso 27: el alelo T(CA)×10 anotado entero.
    let insertion = at(105);
    let fields: Vec<&str> = insertion.split('\t').collect();
    let mut expected = String::from("GT");
    expected.push_str(&"CA".repeat(10));
    let index = fields[4]
        .split(',')
        .position(|alt| alt == expected)
        .unwrap();
    let info: BTreeMap<&str, Vec<&str>> = fields[7]
        .split(';')
        .map(|field| {
            let (key, value) = field.split_once('=').unwrap();
            (key, value.split(',').collect())
        })
        .collect();
    assert_eq!(
        (info["RUC"][index], info["RB"][index]),
        ("10.5", "21"),
        "{insertion}"
    );
    // Caso 24: la deleción anclada en la última T del (AAT)×6 sale fundida.
    let deletion = at(161);
    assert!(
        deletion.split('\t').nth(3).unwrap().ends_with("AATG"),
        "{deletion}"
    );
    // Caso 26: el SNV del (GT)×8 es un ALT del registro del microsatélite.
    let snv = at(215);
    let mut absorbed = format!("C{}", "GT".repeat(8));
    absorbed.replace_range(7..8, "C");
    assert!(
        snv.split('\t')
            .nth(4)
            .unwrap()
            .split(',')
            .any(|alt| alt == absorbed),
        "{snv}"
    );
    // El SNV del ancla del A×10, fundido con él.
    let anchor = at(267);
    assert!(
        anchor
            .split('\t')
            .nth(4)
            .unwrap()
            .split(',')
            .any(|alt| alt.starts_with('T')),
        "{anchor}"
    );
    // Caso 22: nada tras la N.
    assert!(
        records
            .iter()
            .all(|r| r.split('\t').nth(1).unwrap().parse::<usize>().unwrap() < 300),
        "{records:#?}"
    );
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let counts = &scenario["counts"]["microsatellites"];
    assert_eq!(counts["detected"], 6, "{counts}");
    assert_eq!(counts["absorbed_sites"], 2, "{counts}");
    let GateCounts {
        repeats, trimmed, ..
    } = gate(&out, 2);
    assert!(repeats >= 5 && trimmed >= 3, "{repeats} {trimmed}");
}

/// **La puerta rechaza registros de microsatélite ya recortados.** La verdad
/// buena pasa; la misma verdad pasada por `bcftools norm` (que recorta el
/// ancla y el tracto) y vuelta a comprimir e indexar sigue reproduciendo
/// cada haplotipo con `consensus` y `norm` ya no la cambia, pero ningún
/// registro con `RUS` contiene su tracto entero: la comprobación registro a
/// registro falla, y con ella la puerta.
#[test]
fn the_gate_rejects_trimmed_microsatellite_records() {
    check_versions();
    let dir = workdir("gate_trimmed");
    let flank = "TGACTGCATGCTAGCATGCATCGATGCTAGTCAGTC";
    let bases = format!(
        "{flank}G{}T{flank}C{}G{flank}",
        "CA".repeat(10),
        "AAT".repeat(7)
    );
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [[populations]]
            id = "P"
            size = 10
            [microsatellites]
            mean_steps = 3.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        repeats, trimmed, ..
    } = gate(&out, 2);
    assert_eq!((repeats, trimmed), (2, 2));
    let truth = out.join("truth.vcf.gz");
    let normalized = dir.join("normalized.vcf.gz");
    let norm = tool(
        "bcftools",
        &[
            "norm",
            "-f",
            out.join("reference.fa").to_str().unwrap(),
            "-Oz",
            "-o",
            normalized.to_str().unwrap(),
            truth.to_str().unwrap(),
        ],
    );
    assert!(norm.status.success());
    fs::rename(&normalized, &truth).unwrap();
    assert!(
        tool("tabix", &["-f", "-p", "vcf", truth.to_str().unwrap()])
            .status
            .success()
    );
    let records = vcf_records(&read_gz(&truth));
    let sequences = reference_sequences(&out.join("reference.fa"));
    let error = check_repeat_records(&out, &records, &sequences).unwrap_err();
    assert!(error.contains("does not hold a whole"), "{error}");
    let result = std::panic::catch_unwind(|| gate(&out, 2));
    assert!(result.is_err(), "the gate accepted trimmed records");
}

/// Menor m-1 de la revisión: `bcftools norm` puede **reordenar** registros,
/// y la puerta los empareja por el número que escribe en `ID`, no por el
/// orden de salida. Con esta semilla (hallada por el revisor de la entrega
/// 2b), un registro de microsatélite `AGATT` en 6258 cuyo tracto empieza
/// tras un recorte de `minimal_trim` es llevado por `norm` a 6255, delante
/// del SNP de 6257. La prueba exige que la reordenación ocurra, así que no
/// pasa en vacío; muere si la puerta empareja por posición (el SNP se
/// compararía con el microsatélite y `norm` «lo habría cambiado»).
#[test]
fn records_reordered_by_norm_are_paired_by_number() {
    check_versions();
    let dir = workdir("gate_reordered");
    fs::write(
        dir.join("config.toml"),
        r#"
        seed = "0000000000000000000000000000000000000000000000000000000000431e21"
        ploidy = 1
        [reference]
        composition = { A = 0.45, C = 0.05, G = 0.05, T = 0.45 }
        sequences = [{ id = "c1", length = 13307 }, { id = "c2", length = 965 }]
        [snvs]
        snp_density = 0.02
        indel_density = 0.01
        [[populations]]
        id = "P1"
        size = 1
        frequencies = { model = "uniform", min = 0.05, max = 0.6 }
        [[populations]]
        id = "P2"
        size = 4
        frequencies = { model = "uniform", min = 0.05, max = 0.6 }
        [microsatellites]
        mean_steps = 0.5
        expansion_bias = 0.0
        min_copies = [5, 4, 3, 3, 3, 2]
        [[microsatellites.planted]]
        motif = "AATCT"
        per_mb = 3000
        mean_extra_copies = 0.0
        [output]
        haplotypes = true
        "#,
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let counts = gate(&out, 1);
    assert!(counts.reordered > 0);
    assert!(counts.repeats > 20, "{}", counts.repeats);
}

/// El emparejamiento por número, sin ejecutar nada: una salida de `norm`
/// escrita a mano en otro orden. Muere si se empareja por posición.
#[test]
fn pair_by_number_pairs_records_out_of_order() {
    let normalized = "##fileformat=VCFv4.2\n\
                      c1\t5800\tr1\tAT\tA\t.\tPASS\t.\n\
                      c1\t5801\tr0\tG\tC\t.\tPASS\t.\n";
    let (by_number, order) = pair_by_number(normalized);
    assert_eq!(order, [1, 0]);
    assert!(order.windows(2).any(|pair| pair[0] > pair[1]));
    assert_eq!(by_number["r0"], "c1\t5801\t.\tG\tC\t.\tPASS\t.");
    assert_eq!(by_number["r1"], "c1\t5800\t.\tAT\tA\t.\tPASS\t.");
}

/// Bases A/C/G/T pseudoaleatorias y deterministas.
fn random_bases(length: usize, mut state: u64) -> Vec<u8> {
    (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

/// **Lo suministrado de todas las formas** (entrega 4) frente a `bcftools`,
/// junto a lo generado y con microsatélites que deslizan:
///
/// - forma 1 bis: sitios con `INFO/AF`, uno multialélico que se recorta a una
///   deleción y un SNP (`3700 CGT>C,CAT`);
/// - forma 2: SNP faseados, un multialélico, una deleción sin normalizar
///   (`3004 TT>T`), una deleción de una copia con un SNP de otra dentro (dos
///   registros que se pisan, casos límite 14 y 15) y un registro de
///   microsatélite con ancla y tracto entero, como los de la verdad;
/// - forma 3: una inserción y una deleción que se anulan en una copia (caso
///   límite 19), un SNP en el ancla de una inserción de la misma copia, una
///   inserción justo antes del ancla de una deleción de la misma copia (caso
///   límite 18: desde la versión 0.6.0, dos registros) y un SNP dentro de un
///   `A×12`, que se absorbe con alelos fijados.
#[test]
fn supplied_variants_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_supplied");
    let mut bases = random_bases(4000, 2026);
    let mut put = |at: usize, text: &[u8]| bases[at - 1..at - 1 + text.len()].copy_from_slice(text);
    put(1150, b"G");
    put(1151, &b"CA".repeat(10));
    put(1171, b"T");
    put(2000, b"C");
    put(2001, &[b'A'; 12]);
    put(2013, b"G");
    put(3001, b"GTTTTC");
    put(3101, b"ACGTA");
    put(3199, b"CATGC");
    put(3300, b"T");
    put(3398, b"CGTACGGAC");
    put(3700, b"CGTAA");
    let mut fasta = String::from(">chr1\n");
    for line in bases.chunks(70) {
        fasta.push_str(&String::from_utf8_lossy(line));
        fasta.push('\n');
    }
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    let base = |at: usize| char::from(bases[at - 1]);
    let other = |at: usize| if bases[at - 1] == b'A' { 'G' } else { 'A' };

    let mut genotypes = String::from(
        "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\tA\tC\n",
    );
    for (index, at) in (50..1100).step_by(97).enumerate() {
        let gts = [
            ["0|1", "1|1", "0|0"],
            ["1|0", "0|0", "0|1"],
            ["1|1", "0|1", "1|0"],
        ][index % 3];
        genotypes.push_str(&format!(
            "chr1\t{at}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\n",
            base(at),
            other(at),
            gts.join("\t")
        ));
    }
    let third = |at: usize| {
        ['C', 'T', 'G', 'A']
            .into_iter()
            .find(|b| *b as u8 != bases[at - 1] && *b != other(at))
            .unwrap()
    };
    genotypes.push_str(&format!(
        "chr1\t1300\t.\t{}\t{},{}\t.\t.\t.\tGT\t1|2\t0|2\t1|0\n",
        base(1300),
        other(1300),
        third(1300)
    ));
    genotypes.push_str(&format!(
        "chr1\t1150\t.\tG{tract}\tG{shorter},G{longer}\t.\t.\t.\tGT\t0|2\t0|1\t1|1\n",
        tract = "CA".repeat(10),
        shorter = "CA".repeat(9),
        longer = "CA".repeat(11)
    ));
    genotypes.push_str("chr1\t3004\t.\tTT\tT\t.\t.\t.\tGT\t0|0\t1|0\t0|1\n");
    genotypes.push_str("chr1\t3101\t.\tACG\tA\t.\t.\t.\tGT\t1|0\t0|0\t0|0\n");
    genotypes.push_str("chr1\t3102\t.\tC\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|1\n");
    fs::write(dir.join("genotypes.vcf"), genotypes).unwrap();

    let changes = "individual\tcopy\tcontig\tposition\tref\talt\n\
         C\t1\tchr1\t3200\tA\tATG\n\
         C\t1\tchr1\t3200\tATG\tA\n\
         A\t1\tchr1\t3200\tA\tATG\n\
         B\t2\tchr1\t3300\tT\tC\n\
         B\t2\tchr1\t3300\tT\tTGC\n\
         A\t2\tchr1\t3399\tG\tGCCA\n\
         A\t2\tchr1\t3400\tTACGGA\tT\n\
         C\t2\tchr1\t2005\tA\tC\n";
    fs::write(dir.join("changes.tsv"), changes).unwrap();

    let mut sites =
        String::from("##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    sites.push_str(&format!(
        "chr1\t3600\t.\t{}\t{}\t.\t.\tAF=0.5\n",
        base(3600),
        other(3600)
    ));
    sites.push_str(&format!(
        "chr1\t3650\t.\t{}\t{}\t.\t.\tAF=0.2;AF_Q=0.9\n",
        base(3650),
        other(3650)
    ));
    sites.push_str("chr1\t3700\t.\tCGT\tC,CAT\t.\t.\tAF=0.3,0.4\n");
    fs::write(dir.join("sites.vcf"), sites).unwrap();

    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            vcf = "sites.vcf"
            genotypes = "genotypes.vcf"
            changes = "changes.tsv"
            snps = 150
            indels = 60
            [[populations]]
            id = "P"
            individual_ids = ["A", "B"]
            frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
            [[populations]]
            id = "Q"
            individual_ids = ["C"]
            inbreeding = 0.5
            frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
            [microsatellites]
            mean_steps = 1.5
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 3);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 2);
    assert!(records > 150, "{records}");
    assert_eq!(compared, 3 * 2);
    assert!(repeats >= 2, "{repeats}");
    let truth = read_gz(&out.join("truth.vcf.gz"));
    let records = vcf_records(&truth);
    let at = |pos: &str| {
        records
            .iter()
            .find(|r| r.split('\t').nth(1) == Some(pos))
            .unwrap_or_else(|| panic!("no record at {pos}: {truth}"))
            .split('\t')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    // Caso 19: C#1 se anula y no lleva alelo; A#1 lleva la inserción (las
    // columnas van en el orden de la configuración: A, B, C).
    let record = at("3200");
    assert_eq!((record[3].as_str(), record[4].as_str()), ("A", "ATG"));
    assert_eq!(record[9..], ["1|0", "0|0", "0|0"]);
    // SNP en el ancla de la inserción: un alelo.
    assert_eq!(at("3300")[3..5], ["T", "CGC"]);
    // Caso 18: desde la versión 0.6.0, dos registros (hasta la 0.5.3, uno,
    // `3400 TACGGA>CCAT`, como el programa viejo). La copia 2 de A lleva los
    // dos.
    let record = at("3399");
    assert_eq!((record[3].as_str(), record[4].as_str()), ("G", "GCCA"));
    assert_eq!(record[9], "0|1");
    let record = at("3400");
    assert_eq!((record[3].as_str(), record[4].as_str()), ("TACGGA", "T"));
    assert_eq!(record[9], "0|1");
    // Los registros que se pisan en copias distintas: uno.
    let record = at("3101");
    assert_eq!(record[3..5], ["ACG", "A,ATG"]);
    assert_eq!(record[9..], ["0|0", "1|0", "0|2"]);
    // Los tractos con alelos fijados salen como microsatélites.
    assert!(at("1150")[7].contains("RUS=CA"));
    assert!(at("2000")[7].contains("RUS=A"));
}

/// **Caso límite 147, PC-2 del responsable (21/12/2026)**: una copia con una
/// deleción que acaba en el ancla de un tracto (`201 GTCTGTC>G`, que borra
/// la `C` de la 207) y una inserción en ese ancla (`207 C>CAG`), delante de
/// un `(AG)×12` en 208-231. Con frecuencias (forma 1), con genotipos
/// faseados (forma 2) y con cambios por copia (forma 3), el tracto se
/// retira: `retired 0` en `microsatellites.tsv` y en
/// `counts.microsatellites`, ningún registro de microsatélite, y la puerta
/// externa rehace cada copia. Hasta la 0.7.0 las formas 2 y 3 lo dejaban
/// como `locus 0` y deslizaba (con `mean_steps = 1`, alelos de más o menos
/// `AG` fundidos en el registro de la 201). Muere si `classify` solo mira el
/// alelo de cada copia (las formas 2 y 3).
#[test]
fn a_deletion_ending_at_the_anchor_and_an_insertion_on_it_retire_the_tract_in_every_form() {
    check_versions();
    let dir = workdir("gate_anchor_deletion_and_insertion");
    let mut bases = random_bases(600, 1712);
    bases[200..207].copy_from_slice(b"GTCTGTC");
    bases[207..231].copy_from_slice(&b"AG".repeat(12));
    bases[231] = b'T';
    fs::write(
        dir.join("ref.fa"),
        format!(">s1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    let inputs = [
        (
            "tsv",
            "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
             s1\t201\tGTCTGTC\tG\tP1\t0.3\n\
             s1\t207\tC\tCAG\tP1\t0.3\n"
                .to_owned(),
        ),
        (
            "genotypes",
            "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t\
             P1_1\tP1_2\tP1_3\n\
             s1\t201\t.\tGTCTGTC\tG\t.\t.\t.\tGT\t0|0\t0|0\t1|0\n\
             s1\t207\t.\tC\tCAG\t.\t.\t.\tGT\t0|0\t0|0\t1|0\n"
                .to_owned(),
        ),
        (
            "changes",
            "individual\tcopy\tcontig\tposition\tref\talt\n\
             P1_3\t1\ts1\t201\tGTCTGTC\tG\n\
             P1_3\t1\ts1\t207\tC\tCAG\n"
                .to_owned(),
        ),
    ];
    for (form, input) in inputs {
        let case = dir.join(form);
        fs::create_dir_all(&case).unwrap();
        fs::copy(dir.join("ref.fa"), case.join("ref.fa")).unwrap();
        fs::write(case.join("input"), input).unwrap();
        fs::write(
            case.join("config.toml"),
            format!(
                "seed = \"{SEED}\"\nploidy = 2\n[reference]\nfasta = \"ref.fa\"\n\
                 [snvs]\n{form} = \"input\"\n[[populations]]\nid = \"P1\"\nsize = 3\n\
                 [microsatellites]\nmean_steps = 1.0\nwrite_tracts = true\n\
                 [output]\nhaplotypes = true\n"
            ),
        )
        .unwrap();
        let out = case.join("out");
        run_ok(&case.join("config.toml"), &out, 2);
        let list = fs::read_to_string(out.join("microsatellites.tsv")).unwrap();
        let row = list
            .lines()
            .find(|line| line.starts_with("s1\t207\t208\t231\tAG\t"))
            .unwrap_or_else(|| panic!("{form}: no row for the tract: {list}"));
        assert_eq!(row, "s1\t207\t208\t231\tAG\t12\tretired\t0", "{form}");
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let counts = &scenario["counts"]["microsatellites"];
        let retired = list
            .lines()
            .filter(|line| line.split('\t').nth(6) == Some("retired"))
            .count();
        assert_eq!(retired, 1, "{form}: {list}");
        assert_eq!(counts["retired"], 1, "{form}");
        assert_eq!(counts["absorbed_sites"], 0, "{form}");
        let truth = read_gz(&out.join("truth.vcf.gz"));
        assert!(
            vcf_records(&truth)
                .iter()
                .all(|record| !record.contains("RUS=")),
            "{form}: {truth}"
        );
        gate(&out, 2);
    }
}

/// **Una inserción pegada al ancla no retira el tracto en ninguna forma**
/// (revisión de cierre de la 1.0, hallazgo M1 del área A1; F1-SSR-05,
/// F1-SNV-09). Dos casos sin ningún cambio que toque el tracto:
///
/// - un `(CT)×9` en 31-48 (ancla `C` en la 30), con `26 TCACC>T` en una
///   copia (acaba en el ancla) y `28 A>ACCC` en otra (delante de la tirada
///   `C29 C30 C31`);
/// - un `(AC)×13` en 28-53 (ancla `A` en la 27), con `26 CA>C` y
///   `26 C>CAAA` en la misma copia.
///
/// Con frecuencias (forma 1), con genotipos faseados (forma 2) y con cambios
/// por copia (forma 3), el tracto queda como `locus 0` y desliza igual: los
/// recuentos de `counts.microsatellites` coinciden en las tres formas, con
/// cuatro linajes (un tracto fijado por lo suministrado no tiene ninguno). Y la verdad de la forma 3 con `mean_steps = 0`, releída como
/// genotipos (la ida y vuelta), deja el mismo destino. Hasta la 0.9.0 las
/// formas 2 y 3 lo retiraban, porque el alelo de la copia, recortado
/// empezando por el prefijo, dejaba la inserción pegada al tracto. Y una
/// deleción sin normalizar de la forma 2 en la tirada que sigue en el
/// tracto se sigue absorbiendo (solo la inserción en la frontera se alinea
/// a la izquierda). Cada salida pasa la puerta externa.
#[test]
fn an_insertion_next_to_the_anchor_leaves_the_tract_sliding_in_every_form() {
    check_versions();
    let dir = workdir("gate_insertion_next_to_the_anchor");
    let header = "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t\
                  FORMAT\tP1_1\tP1_2\n";
    let cases = [
        (
            "run_of_c",
            "TCCTGTTATGAGGTTTTATTAATTTTCACCCTCTCTCTCTCTCTCTCTATTTACTCCTAGATTTCAATCATCCAAGAT",
            "s1\t30\t31\t48\tCT\t9\t",
            [
                "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
                 s1\t26\tTCACC\tT\tP1\t0.5\n\
                 s1\t28\tA\tACCC\tP1\t0.5\n"
                    .to_owned(),
                format!(
                    "{header}s1\t26\t.\tTCACC\tT\t.\t.\t.\tGT\t1|0\t0|0\n\
                     s1\t28\t.\tA\tACCC\t.\t.\t.\tGT\t0|0\t1|0\n"
                ),
                "individual\tcopy\tcontig\tposition\tref\talt\n\
                 P1_1\t1\ts1\t26\tTCACC\tT\n\
                 P1_2\t1\ts1\t28\tA\tACCC\n"
                    .to_owned(),
            ],
        ),
        (
            "run_of_a",
            "AGGCCTCCGCGATTAGTATTGAACACAACACACACACACACACACACACACACCACAACAACAAGTGTTAGAAACCAAGCGG",
            "s1\t27\t28\t53\tAC\t13\t",
            [
                "contig\tposition\tref\talt\tpopulation_id\talt_af\n\
                 s1\t26\tCA\tC\tP1\t0.5\n\
                 s1\t26\tC\tCAAA\tP1\t0.5\n"
                    .to_owned(),
                format!(
                    "{header}s1\t26\t.\tCA\tC\t.\t.\t.\tGT\t0|0\t0|1\n\
                     s1\t26\t.\tC\tCAAA\t.\t.\t.\tGT\t0|0\t0|1\n"
                ),
                "individual\tcopy\tcontig\tposition\tref\talt\n\
                 P1_2\t2\ts1\t26\tCA\tC\n\
                 P1_2\t2\ts1\t26\tC\tCAAA\n"
                    .to_owned(),
            ],
        ),
    ];
    let run = |case: &Path, form: &str, input: &str, mean_steps: &str| {
        fs::create_dir_all(case).unwrap();
        fs::copy(dir.join("ref.fa"), case.join("ref.fa")).unwrap();
        fs::write(case.join("input"), input).unwrap();
        fs::write(
            case.join("config.toml"),
            format!(
                "seed = \"{SEED}\"\nploidy = 2\n[reference]\nfasta = \"ref.fa\"\n\
                 [snvs]\n{form} = \"input\"\n[[populations]]\nid = \"P1\"\nsize = 2\n\
                 [microsatellites]\nmean_steps = {mean_steps}\nwrite_tracts = true\n\
                 [output]\nhaplotypes = true\n"
            ),
        )
        .unwrap();
        let out = case.join("out");
        run_ok(&case.join("config.toml"), &out, 2);
        gate(&out, 2);
        let list = fs::read_to_string(out.join("microsatellites.tsv")).unwrap();
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        (list, scenario["counts"]["microsatellites"].clone(), out)
    };
    let run_of_c = cases[0].1;
    for (name, bases, tract, inputs) in cases {
        fs::write(dir.join("ref.fa"), format!(">s1\n{bases}\n")).unwrap();
        let mut counts = Vec::new();
        for (form, input) in ["tsv", "genotypes", "changes"].into_iter().zip(&inputs) {
            let (list, form_counts, _) = run(&dir.join(name).join(form), form, input, "1.0");
            let row = list
                .lines()
                .find(|line| line.starts_with(tract))
                .unwrap_or_else(|| panic!("{name} {form}: no row for the tract: {list}"));
            assert_eq!(row, format!("{tract}locus\t0"), "{name} {form}");
            assert_eq!(form_counts["retired"], 0, "{name} {form}");
            assert_eq!(
                form_counts["slippage_lineages_per_locus"], 4,
                "{name} {form}: the tract slides"
            );
            counts.push(form_counts);
        }
        assert_eq!(counts[0], counts[1], "{name}: frequencies and genotypes");
        assert_eq!(counts[0], counts[2], "{name}: frequencies and changes");
        // La ida y vuelta, sin deslizamiento: la verdad de la forma 3
        // releída como genotipos.
        let (list, _, out) = run(&dir.join(name).join("still"), "changes", &inputs[2], "0.0");
        assert!(list.contains(&format!("{tract}locus\t0")), "{name}: {list}");
        let truth = out.join("truth.vcf.gz");
        let (list, _, _) = run(
            &dir.join(name).join("round_trip"),
            "genotypes",
            &read_gz(&truth),
            "0.0",
        );
        assert!(
            list.contains(&format!("{tract}locus\t0")),
            "{name} round trip: {list}"
        );
    }
    // Una deleción de la forma 2 sin normalizar en la tirada que sigue en el
    // tracto (`30 CCT>CT`, borra una `C`) se juzga como se aplica, dentro
    // del tracto: se absorbe. Juzgada alineada a la izquierda (en el ancla)
    // quedaría fuera, se aplicaría dentro del tracto deslizado y el
    // programa abortaría con un defecto interno.
    fs::write(dir.join("ref.fa"), format!(">s1\n{run_of_c}\n")).unwrap();
    let (list, _, _) = run(
        &dir.join("unnormalized_deletion"),
        "genotypes",
        &format!("{header}s1\t30\t.\tCCT\tCT\t.\t.\t.\tGT\t1|0\t0|0\n"),
        "2.0",
    );
    assert!(list.contains("s1\t30\t31\t48\tCT\t9\tlocus\t1"), "{list}");
}

/// La verdad releída como genotipos faseados (la ida y vuelta de la entrega
/// 4) también pasa la puerta: el segundo escenario lee la referencia y la
/// verdad del primero, con microsatélites y media de pasos 0.
#[test]
fn a_truth_read_back_as_genotypes_passes_the_external_gate() {
    check_versions();
    let dir = workdir("gate_round_trip");
    fs::write(
        dir.join("first.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            composition = {{ A = 0.35, C = 0.15, G = 0.15, T = 0.35 }}
            sequences = [{{ id = "c1", length = 15000 }}, {{ id = "c2", length = 2000 }}]
            [snvs]
            snp_density = 0.03
            indel_density = 0.01
            [[populations]]
            id = "P1"
            size = 5
            frequencies = {{ model = "uniform", min = 0.05, max = 0.5 }}
            [microsatellites]
            mean_steps = 2.0
            [[microsatellites.planted]]
            motif = "A"
            per_mb = 1500
            mean_extra_copies = 3.0
            [[microsatellites.planted]]
            motif = "CA"
            per_mb = 1000
            mean_extra_copies = 4.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    run_ok(&dir.join("first.toml"), &dir.join("first"), 2);
    fs::write(
        dir.join("second.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "first/reference.fa"
            [snvs]
            genotypes = "first/truth.vcf.gz"
            [[populations]]
            id = "P1"
            size = 5
            [microsatellites]
            mean_steps = 0.0
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let second = dir.join("second");
    run_ok(&dir.join("second.toml"), &second, 2);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&second, 2);
    assert!(records > 300, "{records}");
    assert_eq!(compared, 5 * 2 * 2);
    assert!(repeats > 10, "{repeats}");
}

/// **Los casos límite 51 a 54 escritos a mano** frente a `bcftools`: SNP en
/// el ancla de una deleción de su copia (dos registros en la misma posición,
/// el pequeño primero), `*` en un SNP y en un microsatélite que borró la
/// deleción, inversión con un microsatélite dentro, duplicación con un SNP de
/// su copia, dos deleciones de copias distintas que se solapan (en la
/// primera, la otra copia lleva 0; en la segunda, `*`, también para la
/// copia cuya deleción pequeña borró su ancla) y una inserción.
/// `consensus` reconstruye cada copia y `norm` no cambia nada.
#[test]
fn hand_written_structural_cases_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_structural_cases");
    common::write_structural_cases(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert_eq!(compared, 2 * 2);
    assert_eq!(records, 15);
}

/// **El convenio literal de `*` no pasa la puerta** (hallazgo del 10/11/2026,
/// caso límite 54): con `*` para la copia de la segunda deleción en el
/// registro de la primera, que empieza antes, `consensus` escribiría el
/// asterisco en la secuencia; la reconstrucción propia lo rechaza. Con 0,
/// como escribe el programa, reconstruye las dos copias.
#[test]
fn the_gate_rejects_a_star_before_the_copy_change() {
    let bases = random_bases(200, 7);
    let mut sequences = BTreeMap::new();
    sequences.insert("c".to_owned(), bases.clone());
    let deletion = |anchor: usize, length: usize, gt: &str| {
        format!(
            "c\t{}\t.\t{}\t{},*\t.\tPASS\tSVTYPE=DEL;SVLEN={length},.\tGT\t{gt}",
            anchor + 1,
            String::from_utf8_lossy(&bases[anchor..=anchor + length]),
            bases[anchor] as char
        )
    };
    // Copia 1: borra 21..80 (ancla 20, base 1); copia 2: borra 51..120.
    let literal = [deletion(19, 60, "1|2"), deletion(49, 70, "2|1")];
    let error = rebuild_copy(&literal, &sequences, 0, 2, false).unwrap_err();
    assert!(error.contains("outside a change"), "{error}");
    let written = [deletion(19, 60, "1|0"), deletion(49, 70, "2|1")];
    let first = &rebuild_copy(&written, &sequences, 0, 1, false).unwrap()["c"].0;
    assert_eq!(first, &[&bases[..20], &bases[80..]].concat());
    let second = &rebuild_copy(&written, &sequences, 0, 2, false).unwrap()["c"].0;
    assert_eq!(second, &[&bases[..50], &bases[120..]].concat());
}

/// La configuración de los estructurales sorteados con variación densa.
fn structural_scenario(ploidy: usize, max_length: usize, duplication_max: usize) -> String {
    format!(
        r#"
        seed = "{SEED}"
        ploidy = {ploidy}
        [reference]
        composition = {{ A = 0.35, C = 0.15, G = 0.15, T = 0.35 }}
        sequences = [{{ id = "c1", length = 40000 }}, {{ id = "c2", length = 3000 }}]
        [snvs]
        snp_density = 0.03
        indel_density = 0.008
        [[populations]]
        id = "P1"
        size = 4
        frequencies = {{ model = "uniform", min = 0.05, max = 0.6 }}
        [[populations]]
        id = "P2"
        size = 3
        frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
        [microsatellites]
        mean_steps = 2.0
        [[microsatellites.planted]]
        motif = "A"
        per_mb = 800
        mean_extra_copies = 3.0
        [[microsatellites.planted]]
        motif = "CA"
        per_mb = 600
        mean_extra_copies = 4.0
        [structural.deletions]
        mean = 3.0
        max_length = {max_length}
        [structural.insertions]
        mean = 2.0
        max_length = {max_length}
        [structural.tandem_duplications]
        mean = 2.0
        max_length = {duplication_max}
        copies = 3
        [structural.inversions]
        mean = 2.0
        max_length = {max_length}
        [output]
        haplotypes = true
        "#
    )
}

/// **Estructurales explícitos sorteados entre variación densa** (SNP,
/// *indels*, microsatélites plantados que deslizan), diploides y triploides:
/// todos hasta 1000 pb, de modo que `consensus` reconstruye cada copia, y
/// `norm` no cambia ningún registro; hay `*` y estructurales que pisan
/// variantes pequeñas de su copia.
#[test]
fn explicit_structurals_among_dense_variation_pass_the_external_gate() {
    check_versions();
    for ploidy in [2, 3] {
        let dir = workdir(&format!("gate_structural_dense_{ploidy}"));
        fs::write(
            dir.join("config.toml"),
            structural_scenario(ploidy, 1000, 500),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 3);
        let GateCounts {
            records, compared, ..
        } = gate(&out, ploidy);
        assert!(records > 1000, "{records}");
        assert_eq!(compared, 7 * ploidy * 2);
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let counts = &scenario["counts"];
        let structural = &counts["structural"];
        assert_eq!(structural["vcf_symbolic_records"], 0, "{structural}");
        for class in [
            "deletions",
            "insertions",
            "tandem_duplications",
            "inversions",
        ] {
            assert!(
                structural[class].as_u64().unwrap() > 5,
                "{class}: {structural}"
            );
        }
        assert!(
            structural["small_alleles_cancelled"].as_u64().unwrap() > 20,
            "{structural}"
        );
        assert!(
            counts["vcf_star_records"].as_u64().unwrap() > 20,
            "{counts}"
        );
    }
}

/// **Estructurales simbólicos** (por encima de 1000 pb) mezclados con
/// explícitos: `consensus` no los admite y la puerta los juzga con la
/// reconstrucción propia (longitud y bordes); `norm` no cambia nada.
/// Caso límite 50: ningún `END` pasa de la longitud de su secuencia.
#[test]
fn symbolic_structurals_pass_the_own_check() {
    check_versions();
    let dir = workdir("gate_structural_symbolic");
    // Dos inserciones simbólicas de longitud distinta en la misma ancla, de
    // copias distintas (hallazgo de la revisión: salían en un registro con
    // el `SVLEN` de una sola).
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         P1_1\t1\tc1\t20000\tINS\t1200\t.\n\
         P2_1\t2\tc1\t20000\tINS\t1300\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        structural_scenario(2, 3000, 1500).replace(
            "[structural.deletions]",
            "[structural]\n        list = \"sv.tsv\"\n        [structural.deletions]",
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert!(records > 1000, "{records}");
    assert_eq!(compared, 7 * 2 * 2);
    let text = read_gz(&out.join("truth.vcf.gz"));
    let lengths: BTreeMap<String, usize> = text
        .lines()
        .filter_map(|line| line.strip_prefix("##contig=<ID="))
        .map(|rest| {
            let (id, length) = rest.trim_end_matches('>').split_once(",length=").unwrap();
            (id.to_owned(), length.parse().unwrap())
        })
        .collect();
    let mut symbolic = BTreeMap::new();
    for record in vcf_records(&text) {
        let f: Vec<&str> = record.split('\t').collect();
        if let Some(kind) = f[4].split(',').next().filter(|alt| alt.starts_with('<')) {
            *symbolic.entry(kind.to_owned()).or_insert(0) += 1;
            let end: usize = f[7]
                .split(';')
                .find_map(|field| field.strip_prefix("END="))
                .unwrap()
                .parse()
                .unwrap();
            assert!(end < lengths[f[0]], "{record}");
        }
    }
    let at_20000: Vec<String> = vcf_records(&text)
        .into_iter()
        .filter(|r| r.starts_with("c1\t20000\t") && r.contains("<INS>"))
        .collect();
    assert_eq!(at_20000.len(), 2, "{at_20000:?}");
    for kind in ["<DEL>", "<INS>", "<DUP:TANDEM>", "<INV>"] {
        assert!(
            symbolic.get(kind).copied().unwrap_or(0) > 2,
            "{kind}: {symbolic:?}"
        );
    }
}

/// **Lo suministrado sin normalizar junto a estructurales de su copia**
/// (hallazgo de la revisión de la entrega 6): un `1009 TT>T` de la forma 2 en
/// una tira de T (1001..1010) sale en la verdad alineado en 1000. La copia 1
/// de I1, con una inserción de 60 pb tras la 1003, y la copia 1 de I2, con
/// una deleción de 941..1003, lo anulan; la copia 2 de I1 lo conserva y la 1
/// de I2 lleva `*` en él (su deleción borró la 1000). Antes, `consensus` no
/// reproducía la primera y la segunda abortaba con un defecto interno.
#[test]
fn unnormalized_supplied_genotypes_next_to_structurals_pass_the_gate() {
    check_versions();
    let dir = workdir("gate_structural_unnormalized");
    let mut bases = random_bases(3000, 33);
    bases[939] = b'A';
    bases[999] = b'G';
    bases[1000..1010].copy_from_slice(b"TTTTTTTTTT");
    bases[1010] = b'C';
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=3000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
         chr1\t1009\t.\tTT\tT\t.\tPASS\t.\tGT\t1|1\t1|0\n",
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         I1\t1\tchr1\t1003\tINS\t60\t.\n\
         I2\t1\tchr1\t940\tDEL\t63\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            genotypes = "gt.vcf"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2"]
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    gate(&out, 2);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert!(
        records.contains(&"chr1\t1000\t.\tGT\tG,*\t.\tPASS\t.\tGT\t0|1\t2|0".to_owned()),
        "{records:#?}"
    );
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(
        scenario["counts"]["structural"]["small_alleles_cancelled"],
        2
    );
}

/// **Lo suministrado sin normalizar que obliga a fundir varias veces hacia
/// atrás** (caso límite 16; hallazgo medio de la revisión de cierre, área de
/// estructurales y verdad). Tres secuencias, cada una con su cadena de
/// registros de la forma 2 en copias distintas:
///
/// - `chr1`, la reproducción del revisor: `4 T>C`, `5 T>G` y la deleción sin
///   alinear `9 TT>T` en una tira de T (dos fusiones);
/// - `chr2`, cinco registros en una repetición de `CAG` (`3 C>CA`, `4 A>AG`,
///   `5 G>GCA`, `6 C>A` y `7 AGCA>A`, cuatro fusiones);
/// - `chr3`, el escenario de su juez adversario reducido a 60 bases (las
///   1001..1060 de su `chr1`, con sus tres registros de las 1017..1019,
///   el último con una deleción de `GAA` sin alinear).
///
/// Antes cada una abortaba `gps run` con «defecto interno: un registro
/// normalizado … pisa uno ya escrito» (comprobado con el binario de 534c9e8,
/// también cada secuencia por separado). Ahora sale un registro por
/// secuencia y pasa la puerta externa: `norm` no cambia nada y `consensus`
/// de cada copia da su haplotipo.
#[test]
fn unnormalized_supplied_chains_merge_backwards_and_pass_the_gate() {
    check_versions();
    let dir = workdir("gate_unnormalized_chain");
    fs::write(
        dir.join("ref.fa"),
        ">chr1\nGATTTTTTTTCGATCGGATCCATGCAAGCTTGACCA\n\
         >chr2\nGCCAGCAGCAGCAGCG\n\
         >chr3\nACTAAGTAATGATAAGGATGAAGAAGAAGAAGAAGAAGAAGAAGAAGAAGAAGCCAAACT\n",
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=36>\n\
         ##contig=<ID=chr2,length=16>\n##contig=<ID=chr3,length=60>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\tI3\tI4\tI5\n\
         chr1\t4\t.\tT\tC\t.\t.\t.\tGT\t1|0\t0|0\t0|0\t0|0\t0|0\n\
         chr1\t5\t.\tT\tG\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\t0|0\n\
         chr1\t9\t.\tTT\tT\t.\t.\t.\tGT\t0|0\t1|0\t0|0\t0|0\t0|0\n\
         chr2\t3\t.\tC\tCA\t.\t.\t.\tGT\t1|0\t0|0\t0|0\t0|0\t0|0\n\
         chr2\t4\t.\tA\tAG\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\t0|0\n\
         chr2\t5\t.\tG\tGCA\t.\t.\t.\tGT\t0|0\t1|0\t0|0\t0|0\t0|0\n\
         chr2\t6\t.\tC\tA\t.\t.\t.\tGT\t0|0\t0|1\t0|0\t0|0\t0|0\n\
         chr2\t7\t.\tAGCA\tA\t.\t.\t.\tGT\t0|0\t0|0\t1|0\t0|0\t0|0\n\
         chr3\t17\t.\tG\tA\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t0|0\t1|0\n\
         chr3\t18\t.\tA\tC\t.\t.\t.\tGT\t1|0\t0|0\t1|0\t0|0\t0|0\n\
         chr3\t19\t.\tTGAAGAAGAAGAAGAAGAAGAAGAAGAAGAAGAA\t\
         AGAAGAAGAAGAAGAAGAAGAAGAAGAA,AGAGGAAGAAGAAGAAGAAGAAGAAGAAGAAGAA,\
         TGAGGAAGAAGAAGAAGAAGAAGAAGAAGAAGAA\t.\t.\t.\tGT\t2|2\t2|3\t2|2\t2|2\t1|2\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            genotypes = "gt.vcf"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2", "I3", "I4", "I5"]
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 3);
    assert_eq!(
        vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
        [
            "chr1\t4\t.\tTT\tCT,T,TG\t.\tPASS\t.\tGT\t1|3\t2|0\t0|0\t0|0\t0|0",
            "chr2\t3\t.\tCAGC\tC,CAAGC,CAGA,CAGCAC,CAGGC\t.\tPASS\t.\tGT\t2|5\t4|3\t1|0\t0|0\t0|0",
            "chr3\t17\t.\tGATGAAG\tA,GAAGAGG,GATGAGG,GCAGAGG\t.\tPASS\t.\tGT\t4|2\t2|3\t4|2\t2|2\t1|2",
        ]
    );
}

/// **La guarda de la reconstrucción propia** que admite dos cambios
/// aplicados en la misma posición: solo un cambio anclado (o simbólico)
/// justo detrás de un cambio de una base aplicado en esa posición. Un SNP
/// sobre otro SNP, o un cambio anclado dentro de una deleción ya aplicada,
/// son solapes y la puerta los rechaza (es el único juez con simbólicos).
#[test]
fn the_own_check_rejects_overlapping_applied_changes() {
    let bases = random_bases(100, 9);
    let mut sequences = BTreeMap::new();
    sequences.insert("c".to_owned(), bases.clone());
    let base = |i: usize| bases[i] as char;
    let other = |i: usize| if bases[i] == b'A' { 'C' } else { 'A' };
    let record = |pos0: usize, reference: &str, alternate: &str| {
        format!(
            "c\t{}\t.\t{reference}\t{alternate}\t.\tPASS\t.\tGT\t1",
            pos0 + 1
        )
    };
    let snp = record(10, &base(10).to_string(), &other(10).to_string());
    // SNP y después una inserción anclada en la misma base: se admite.
    let insertion = record(10, &base(10).to_string(), &format!("{}GG", base(10)));
    let rebuilt = &rebuild_copy(&[snp.clone(), insertion], &sequences, 0, 1, false).unwrap()["c"].0;
    let mut expected = bases[..10].to_vec();
    expected.extend_from_slice(format!("{}GG", other(10)).as_bytes());
    expected.extend_from_slice(&bases[11..]);
    assert_eq!(rebuilt, &expected);
    // SNP sobre SNP en la misma posición: no anclado, solape.
    let second = record(10, &base(10).to_string(), "N");
    let error = rebuild_copy(&[snp, second], &sequences, 0, 1, false).unwrap_err();
    assert!(error.contains("overlap"), "{error}");
    // Deleción de 11..14 y un cambio anclado en 12: dentro de lo borrado.
    let deletion = record(
        10,
        std::str::from_utf8(&bases[10..15]).unwrap(),
        &base(10).to_string(),
    );
    let inside = record(12, &base(12).to_string(), &format!("{}T", base(12)));
    let error = rebuild_copy(&[deletion, inside], &sequences, 0, 1, false).unwrap_err();
    assert!(error.contains("overlap"), "{error}");
}

/// **Las duplicaciones dispersas e invertidas escritas a mano** (entrega 6b,
/// F1-EST-07) frente a `bcftools`: dispersa a otra secuencia, de tándem
/// invertida con tres copias, dispersa invertida tras un SNP de su ancla y
/// una de tándem de las de la entrega 6. Todas explícitas: `consensus`
/// reconstruye cada copia y `norm` no cambia nada.
#[test]
fn hand_written_duplication_cases_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_duplication_cases");
    common::write_duplication_cases(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert_eq!(compared, 2 * 2 * 2);
    // Cuatro duplicaciones y los SNP de 1050, 2080, 540 y 3000.
    assert_eq!(records, 8);
}

/// **Las mismas, con divergencia y dos simbólicas** (F1-EST-07): las
/// explícitas llevan la divergencia en `ALT` y la reconstrucción propia las
/// sigue base a base; de la de tándem simbólica solo se comprueban los
/// bordes de lo añadido (la verdad no expresa su divergencia) y la dispersa
/// simbólica es un hueco de `SVLEN` bases. `norm` no cambia nada.
#[test]
fn hand_written_diverged_duplications_pass_the_own_check() {
    check_versions();
    let dir = workdir("gate_duplication_divergence");
    common::write_duplication_cases(&dir);
    common::with_divergence(&dir);
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { compared, .. } = gate_with(&out, 2, true);
    assert_eq!(compared, 2 * 2 * 2);
}

/// **La comprobación propia con huecos de longitud desconocida sigue
/// juzgando los bordes** (entrega 6b): una copia con un hueco encaja con
/// cualquier relleno del hueco, pero no si cambia una base justo antes o
/// justo después de él, ni si falta el último tramo; con dos huecos, el
/// tramo de en medio debe estar entre los dos, después del primero (no vale
/// encontrarlo en lo que ya casó el primero), y el último tramo debe acabar
/// el haplotipo (no vale que aparezca antes del final). Los dos últimos
/// casos los añadió la revisión de la entrega 6b: sin ellos sobrevivían
/// buscar el tramo de en medio desde el principio y no exigir el final.
#[test]
fn the_own_check_with_gaps_still_judges_the_borders() {
    let rebuilt: Rebuilt = (b"AACCGGTTACGTTTGGCCAA".to_vec(), vec![false; 20], vec![8]);
    let haplotype = b"AACCGGTTxxxxxACGTTTGGCCAA";
    assert_eq!(compare_rebuilt(haplotype, &rebuilt), Ok(()));
    assert_eq!(compare_rebuilt(b"AACCGGTTACGTTTGGCCAA", &rebuilt), Ok(()));
    for wrong in [
        b"AACCGGTAxxxxxACGTTTGGCCAA".as_slice(),
        b"AACCGGTTxxxxxCCGTTTGGCCAA".as_slice(),
        b"AACCGGTTxxxxxACGTTTGGCCA".as_slice(),
        b"AACCGGT".as_slice(),
    ] {
        assert!(
            compare_rebuilt(wrong, &rebuilt).is_err(),
            "{}",
            String::from_utf8_lossy(wrong)
        );
    }
    let two: Rebuilt = (b"AAAACCCCGGGG".to_vec(), vec![false; 12], vec![4, 8]);
    assert_eq!(compare_rebuilt(b"AAAAxCCCCyyGGGG", &two), Ok(()));
    assert!(compare_rebuilt(b"AAAAxCCyyGGGG", &two).is_err());
    assert!(compare_rebuilt(b"AAAAxGGGGyyCCCC", &two).is_err());
    let repeated: Rebuilt = (b"AAAAAAAAGGGG".to_vec(), vec![false; 12], vec![4, 8]);
    assert!(compare_rebuilt(b"AAAAGGGG", &repeated).is_err());
    assert_eq!(compare_rebuilt(b"AAAAxAAAAGGGG", &repeated), Ok(()));
    assert!(compare_rebuilt(b"AAAAxCCCCGGGGzz", &two).is_err());
}

/// El escenario sorteado de las duplicaciones de la entrega 6b: el de la
/// entrega 6 con divergencia e invertidas en las de tándem y dispersas con
/// divergencia, invertidas y origen hasta `dispersed_max`.
fn duplication_scenario(
    ploidy: usize,
    max_length: usize,
    duplication_max: usize,
    dispersed_max: usize,
) -> String {
    structural_scenario(ploidy, max_length, duplication_max)
        .replace(
            "copies = 3\n",
            "copies = 3\n        divergence = 0.02\n        divergence_indel_fraction = 0.3\n        \
             inverted_fraction = 0.4\n",
        )
        .replace(
            "[output]",
            &format!(
                "[structural.dispersed_duplications]\n        mean = 2.0\n        \
                 max_length = {dispersed_max}\n        divergence = 0.02\n        \
                 divergence_indel_fraction = 0.3\n        inverted_fraction = 0.4\n        \
                 [output]"
            ),
        )
}

/// **Duplicaciones dispersas, invertidas y divergentes sorteadas entre
/// variación densa**, diploides y triploides (F1-EST-07): todas explícitas,
/// de modo que `consensus` reconstruye cada copia, y `norm` no cambia ningún
/// registro. Con divergencia 0,02, la última base insertada casi nunca
/// cambia: eso lo cubre
/// [`heavily_diverged_short_duplications_pass_the_external_gate`]. El
/// recuento de la divergencia se acerca a la tasa por lo añadido, medido en
/// la verdad (`SVLEN × (CN − 1)` en las de tándem, el origen en las
/// dispersas), y a la fracción de *indels* pedida.
#[test]
fn explicit_dispersed_inverted_and_diverged_duplications_pass_the_external_gate() {
    check_versions();
    for ploidy in [2, 3] {
        let dir = workdir(&format!("gate_duplication_dense_{ploidy}"));
        fs::write(
            dir.join("config.toml"),
            duplication_scenario(ploidy, 1000, 500, 1000),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 3);
        let GateCounts {
            records, compared, ..
        } = gate(&out, ploidy);
        assert!(records > 1000, "{records}");
        assert_eq!(compared, 7 * ploidy * 2);
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let structural = &scenario["counts"]["structural"];
        assert_eq!(structural["vcf_symbolic_records"], 0, "{structural}");
        for key in [
            "dispersed_duplications",
            "tandem_duplications",
            "inverted_duplications",
        ] {
            assert!(
                structural[key].as_u64().unwrap() > 10,
                "{key}: {structural}"
            );
        }
        let mut added = 0;
        for record in vcf_records(&read_gz(&out.join("truth.vcf.gz"))) {
            let f: Vec<&str> = record.split('\t').collect();
            let info: BTreeMap<&str, &str> = f[7]
                .split(';')
                .filter_map(|field| field.split_once('='))
                .collect();
            let carriers = f[9..]
                .iter()
                .flat_map(|gt| gt.split('|'))
                .filter(|allele| *allele == "1")
                .count();
            if info.get("SVTYPE") == Some(&"DUP") {
                let length: usize = info["SVLEN"].split(',').next().unwrap().parse().unwrap();
                let copies: usize = info["CN"].split(',').next().unwrap().parse().unwrap();
                added += length * (copies - 1) * carriers;
            } else if let Some(origin) = info.get("ORIGIN") {
                let (from, to) = origin.split_once(':').unwrap().1.split_once('-').unwrap();
                let length = to.parse::<usize>().unwrap() - from.parse::<usize>().unwrap() + 1;
                added += length * carriers;
            }
        }
        let changes = structural["divergence_base_changes"].as_u64().unwrap() as f64;
        let indels = structural["divergence_indels"].as_u64().unwrap() as f64;
        let expected = 0.02 * added as f64;
        assert!(
            ((changes + indels) - expected).abs() < 0.1 * expected,
            "{} de {expected}",
            changes + indels
        );
        let fraction = indels / (changes + indels);
        assert!((fraction - 0.3).abs() < 0.06, "{fraction}");
    }
}

/// **Duplicaciones dispersas, invertidas y divergentes simbólicas** (por
/// encima de 1000 pb) mezcladas con explícitas (F1-EST-07): la comprobación
/// propia (con lo añadido por un `<DUP:TANDEM>` como hueco de longitud
/// desconocida y la dispersa simbólica como `<INS>` de `SVLEN` bases) y
/// `norm`. `scenario.json` cuenta las simbólicas con divergencia, y las
/// dispersas simbólicas llevan su origen.
#[test]
fn symbolic_dispersed_inverted_and_diverged_duplications_pass_the_own_check() {
    check_versions();
    let dir = workdir("gate_duplication_symbolic");
    fs::write(
        dir.join("config.toml"),
        duplication_scenario(2, 3000, 1500, 3000),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records, compared, ..
    } = gate_with(&out, 2, true);
    assert!(records > 1000, "{records}");
    assert_eq!(compared, 7 * 2 * 2);
    let text = read_gz(&out.join("truth.vcf.gz"));
    let symbolic_dispersed = vcf_records(&text)
        .iter()
        .filter(|r| r.contains("\t<INS>") && r.contains("ORIGIN="))
        .count();
    assert!(symbolic_dispersed > 2, "{symbolic_dispersed}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let structural = &scenario["counts"]["structural"];
    assert!(
        structural["symbolic_duplications_with_divergence"]
            .as_u64()
            .unwrap()
            > 5,
        "{structural}"
    );
}

/// **Una inserción de la copia justo delante del origen de una dispersa
/// invertida no entra en lo copiado** (hallado al revisar la entrega 6b). La
/// copia 1 de I1 inserta `GA` tras la 1000 y copia, invertido, el origen
/// 1001..1080 tras la 2000 (una C). Si la inserción entrara en el cuerpo, lo
/// insertado acabaría en la complementaria de su G, una C como el ancla, y
/// `norm` alinearía el registro; sin ella, acaba en la complementaria de la
/// A de 1001. `consensus` reconstruye las copias y `norm` no cambia nada.
#[test]
fn an_insertion_before_an_inverted_origin_is_not_copied() {
    check_versions();
    let dir = workdir("gate_duplication_origin_insertion");
    let mut bases = random_bases(3000, 55);
    bases[999] = b'T';
    bases[1000] = b'A';
    bases[1079] = b'G';
    bases[1999] = b'C';
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\nI1\t1\tchr1\t1000\tT\tTGA\n",
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
         source_position\torientation\n\
         I1\t1\tchr1\t2000\tDISP\t80\t.\tchr1\t1001\t-\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2"]
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 2);
    let disp = vcf_records(&read_gz(&out.join("truth.vcf.gz")))
        .into_iter()
        .find(|r| r.contains("ORIGIN="))
        .unwrap();
    let alternate = disp.split('\t').nth(4).unwrap();
    assert_eq!(alternate.len(), 81, "{disp}");
    assert!(alternate.ends_with('T'), "{disp}");
}

/// **Una inserción anclada en la última base del cuerpo no se copia**
/// (F1-EST-08, la otra mitad de la regla del caso límite 64; hallazgo menor
/// de la revisión de cierre, área de estructurales y verdad). La copia 1 de
/// I1 lleva una duplicación en tándem invertida de 80 pb anclada en la 1000
/// (cuerpo 1001..1080) y la inserción `1080 G>GTA`, anclada en la última
/// base del cuerpo: queda solo en su sitio, y lo añadido por la duplicación
/// es el complementario inverso del cuerpo de la referencia, sin `TA`. Muere
/// si el cuerpo copia también lo anclado en su última base (el `ALT` mediría
/// 83 bases, empezando por `TTA`); la puerta externa no lo ve, porque el VCF
/// y el haplotipo del mutante siguen siendo coherentes entre sí.
#[test]
fn an_insertion_on_the_last_body_base_is_not_copied() {
    check_versions();
    let dir = workdir("gate_duplication_last_base_insertion");
    let mut bases = random_bases(3000, 57);
    bases[999] = b'T';
    bases[1000] = b'C';
    bases[1079] = b'G';
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\nI1\t1\tchr1\t1080\tG\tGTA\n",
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
         source_position\torientation\n\
         I1\t1\tchr1\t1000\tDUP\t80\t2\t.\t.\t-\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["I1", "I2"]
            [structural]
            list = "sv.tsv"
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 2);
    let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let duplication = truth
        .iter()
        .find(|r| r.contains("SVTYPE=DUP"))
        .unwrap_or_else(|| panic!("{truth:#?}"));
    let mut expected = b"T".to_vec();
    expected.extend(reverse_complement(&bases[1000..1080]));
    assert_eq!(
        duplication.split('\t').nth(4).unwrap(),
        String::from_utf8_lossy(&expected),
        "{duplication}"
    );
    assert!(
        truth.contains(&"chr1\t1080\t.\tG\tGTA\t.\tPASS\t.\tGT\t1|0\t0|0".to_owned()),
        "{truth:#?}"
    );
}

/// **Un `*` solo donde la copia perdió la base según el registro escrito**
/// (hallazgo grave de la revisión de la entrega 6b, su reproducción `rep1`).
/// La forma 2 trae `350 CC>C` sin normalizar sobre `T C C` (349..351): la
/// verdad lo escribe `349 TC>T`, que borra la 350. Una inserción de la
/// copia 1 de I1 tras la 351 (que anula su deleción) tiene su registro en
/// la 351, que las copias de la deleción conservan: llevan 0. Antes
/// llevaban `*` (se decidía con la 351 que borraba el sitio sin normalizar)
/// y `consensus` escribía el asterisco en la secuencia. La comprobación
/// propia exige ahora que un `*` caiga en una base que la copia perdió con
/// seguridad.
#[test]
fn a_star_follows_the_written_record_not_the_supplied_site() {
    check_versions();
    let dir = workdir("gate_star_written_record");
    let mut bases = random_bases(2000, 61);
    bases[347] = b'A';
    bases[348] = b'T';
    bases[349] = b'C';
    bases[350] = b'C';
    bases[351] = b'A';
    fs::write(
        dir.join("ref.fa"),
        format!(">s0\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=s0,length=2000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
         s0\t350\t.\tCC\tC\t.\tPASS\t.\tGT\t1|1\t1|0\n",
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
         I1\t1\ts0\t351\tINS\t60\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        r#"
        seed = "00000000000000000000000000000000000000000000000000000000000000aa"
        [reference]
        fasta = "ref.fa"
        [snvs]
        genotypes = "gt.vcf"
        [[populations]]
        id = "P"
        individual_ids = ["I1", "I2"]
        [structural]
        list = "sv.tsv"
        [output]
        haplotypes = true
        "#,
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    gate(&out, 2);
    let records = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(
        records[0], "s0\t349\t.\tTC\tT\t.\tPASS\t.\tGT\t0|1\t1|0",
        "{records:#?}"
    );
    let insertion: Vec<&str> = records[1].split('\t').collect();
    assert_eq!(insertion[1], "351");
    assert!(!insertion[4].contains('*'), "{}", records[1]);
    assert_eq!((insertion[9], insertion[10]), ("1|0", "0|0"));
}

/// **La guarda de la comprobación propia**: un `*` en un registro cuya
/// `POS` la copia no perdió con seguridad se rechaza aunque caiga dentro de
/// un cambio aplicado (`5 TCC>TC` borra una de las dos C, no se sabe cuál:
/// la 7 puede seguir ahí), y una copia que perdió con seguridad la `POS` por
/// una deleción pequeña no puede llevar 0 en él (`5 TCC>T` borra la 6 y la
/// 7).
#[test]
fn the_own_check_judges_stars_against_small_deletions() {
    let bases = b"AAAATCCAGGGG".to_vec();
    let mut sequences = BTreeMap::new();
    sequences.insert("c".to_owned(), bases);
    let small = |reference: &str, alternate: &str, gt: &str| {
        format!("c\t5\t.\t{reference}\t{alternate}\t.\tPASS\t.\tGT\t{gt}")
    };
    let insertion =
        |gt: &str| format!("c\t7\t.\tC\tCAAAT,*\t.\tPASS\tSVTYPE=INS;SVLEN=4,.\tGT\t{gt}");
    let kept = [small("TCC", "TC", "1|0"), insertion("2|1")];
    let error = rebuild_copy(&kept, &sequences, 0, 1, false).unwrap_err();
    assert!(error.contains("keeps the base"), "{error}");
    let fine = [small("TCC", "TC", "1|0"), insertion("0|1")];
    assert!(rebuild_copy(&fine, &sequences, 0, 1, false).is_ok());
    let lost = [small("TCC", "T", "1|0"), insertion("0|1")];
    let error = rebuild_copy(&lost, &sequences, 0, 1, false).unwrap_err();
    assert!(error.contains("shows the reference"), "{error}");
    let starred = [small("TCC", "T", "1|0"), insertion("2|1")];
    assert!(rebuild_copy(&starred, &sequences, 0, 1, false).is_ok());
}

/// **Duplicaciones cortas con divergencia alta** (F1-EST-07, caso límite 58,
/// a petición de la revisión de la entrega 6b): de 50 a 80 pb, en tándem de
/// 3 copias y dispersas, la mitad invertidas, con divergencia 0,5 y un 30 %
/// de *indels*. La última base insertada cambia en muchas de ellas (se
/// cuenta abajo, contra el cuerpo de la copia), y aun así `norm` no cambia
/// ningún registro y `consensus` reconstruye cada copia: el cambio de base
/// en ella evita el ancla y ninguna deleción se la lleva.
#[test]
fn heavily_diverged_short_duplications_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_duplication_heavy");
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            sequences = [{{ id = "c1", length = 30000 }}, {{ id = "c2", length = 4000 }}]
            [snvs]
            snp_density = 0.005
            indel_density = 0.001
            [[populations]]
            id = "P"
            size = 6
            frequencies = {{ model = "uniform", min = 0.1, max = 0.5 }}
            [structural.tandem_duplications]
            mean = 4.0
            min_length = 50
            max_length = 80
            copies = 3
            divergence = 0.5
            divergence_indel_fraction = 0.3
            inverted_fraction = 0.5
            [structural.dispersed_duplications]
            mean = 4.0
            min_length = 50
            max_length = 80
            divergence = 0.5
            divergence_indel_fraction = 0.3
            inverted_fraction = 0.5
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts { compared, .. } = gate(&out, 2);
    assert_eq!(compared, 6 * 2 * 2);
    // Cuántas duplicaciones acaban lo insertado en otra base que la que
    // daría el cuerpo de la referencia (la última, o la complementaria de la
    // primera si es invertida; así lo pide la divergencia: los SNP de la
    // matriz en esa base se anulan).
    let sequences = reference_sequences(&out.join("reference.fa"));
    let complement = |base: u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    let (mut duplications, mut changed) = (0, 0);
    for record in vcf_records(&read_gz(&out.join("truth.vcf.gz"))) {
        let f: Vec<&str> = record.split('\t').collect();
        let info: BTreeMap<&str, &str> = f[7]
            .split(';')
            .filter_map(|field| field.split_once('='))
            .collect();
        let (seq, from, to) = match (info.get("SVTYPE"), info.get("ORIGIN")) {
            (_, Some(origin)) => {
                let (contig, span) = origin.split_once(':').unwrap();
                let (a, b) = span.split_once('-').unwrap();
                (
                    contig,
                    a.parse::<usize>().unwrap(),
                    b.parse::<usize>().unwrap(),
                )
            }
            (Some(&"DUP"), None) => {
                let pos: usize = f[1].parse().unwrap();
                let length: usize = info["SVLEN"].split(',').next().unwrap().parse().unwrap();
                (f[0], pos + 1, pos + length)
            }
            _ => continue,
        };
        let bases = &sequences[seq];
        let last = *f[4].split(',').next().unwrap().as_bytes().last().unwrap();
        duplications += 1;
        if last != bases[to - 1] && last != complement(bases[from - 1]) {
            changed += 1;
        }
    }
    assert!(duplications > 30, "{duplications}");
    assert!(changed > 5, "{changed} de {duplications}");
}

/// El escenario de las duplicaciones sorteadas con lo de la entrega 7:
/// variantes privadas densas con portadores extra y, en diploides, F por
/// individuo y tramos de homocigosis.
fn private_scenario(ploidy: usize) -> String {
    let mut extra = String::from(
        "[private]\n        snp_per_mb = 1500\n        indel_mean = 25\n        \
         max_extra_carriers = 2\n        ",
    );
    if ploidy == 2 {
        extra.push_str(
            "[roh]\n        mean = 3\n        min_length = 2000\n        max_length = 9000\n        ",
        );
    }
    let config = duplication_scenario(ploidy, 1000, 500, 1000)
        .replace("[output]", &format!("{extra}[output]"));
    if ploidy == 2 {
        config.replace(
            "size = 4\n",
            "size = 4\n        individual_inbreeding = { model = \"uniform\", min = 0.1, max = 0.9 }\n",
        )
    } else {
        config
    }
}

/// **Variantes privadas, F por individuo y tramos de homocigosis entre
/// variación densa** (entrega 7, F1-PRIV-02 y F1-IND-06): matriz con SNP e
/// *indels*, microsatélites plantados que deslizan, estructurales explícitos
/// de las cinco clases con divergencia e invertidas, privadas densas (unas
/// 60 por copia, *indels* en tiras de A y T que no son microsatélite) con
/// hasta dos portadores extra; en diploides, además, F por individuo y
/// tramos de homocigosis. `consensus` reconstruye cada copia y `norm` no
/// cambia ningún registro sin microsatélite.
#[test]
fn private_variants_and_inbreeding_pass_the_external_gate() {
    check_versions();
    for ploidy in [2, 3] {
        let dir = workdir(&format!("gate_private_{ploidy}"));
        fs::write(dir.join("config.toml"), private_scenario(ploidy)).unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 3);
        let GateCounts {
            records,
            compared,
            repeats,
            ..
        } = gate(&out, ploidy);
        assert!(records > 1000, "{records}");
        assert!(repeats > 5, "{repeats}");
        assert_eq!(compared, 7 * ploidy * 2);
        let scenario: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
        let counts = &scenario["counts"];
        let private = &counts["private"];
        let at_least = |value: &serde_json::Value, minimum: u64| {
            assert!(value.as_u64().unwrap() >= minimum, "{counts}");
        };
        at_least(&private["placed"], 40 * 7 * ploidy as u64);
        at_least(&private["insertions"], 20);
        at_least(&private["deletions"], 20);
        at_least(&private["extra_carriers"], 100);
        at_least(&counts["structural"]["small_alleles_cancelled"], 20);
        at_least(&counts["vcf_star_records"], 20);
        at_least(&counts["vcf_multiallelic_records"], 5);
        if ploidy == 2 {
            assert!(
                counts["roh"]["genome_fraction_mean"].as_f64().unwrap() > 0.1,
                "{counts}"
            );
            let inbreeding: Vec<f64> = scenario["individuals"]
                .as_array()
                .unwrap()
                .iter()
                .filter_map(|i| i["inbreeding"].as_f64())
                .collect();
            assert_eq!(inbreeding.len(), 7);
        }
    }
}

/// **Los casos límite 51 a 54 escritos a mano con privadas, un tramo de
/// homocigosis que cubre la secuencia entera y F por individuo**: lo
/// suministrado, los estructurales y las privadas no se tocan dentro del
/// tramo (F1-IND-06), y `consensus` reconstruye cada copia.
#[test]
fn hand_written_structural_cases_with_privates_and_a_run_pass_the_external_gate() {
    check_versions();
    let dir = workdir("gate_structural_cases_private");
    common::write_structural_cases(&dir);
    let config = fs::read_to_string(dir.join("config.toml")).unwrap();
    fs::write(
        dir.join("config.toml"),
        config
            .replace(
                "individual_ids = [\"I1\", \"I2\"]",
                "individual_ids = [\"I1\", \"I2\"]\n            \
                 individual_inbreeding = { model = \"uniform\", min = 0.5, max = 1.0 }",
            )
            .replace(
                "[output]",
                "[private]\nsnp_mean = 30\nindel_mean = 10\nmax_extra_carriers = 1\n\
                 [roh]\nmean = 3\nmin_length = 4000\nmax_length = 4000\n[output]",
            ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts { compared, .. } = gate(&out, 2);
    assert_eq!(compared, 2 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        scenario["counts"]["private"]["placed"].as_u64().unwrap() > 60,
        "{scenario}"
    );
    for individual in scenario["individuals"].as_array().unwrap() {
        assert_eq!(individual["roh"]["genome_fraction"], 1.0, "{individual}");
    }
}

/// **Caso límite 71**: una inserción privada anclada justo antes del ancla
/// de un sitio compartido que lleva la misma copia sale en su propio
/// registro, separada de él (caso 18, desde la versión 0.6.0; hasta la 0.5.3
/// salía fundida), y `consensus` reconstruye cada copia. Los sitios
/// suministrados, con frecuencia 1, ocupan las posiciones pares: un *indel*
/// privado solo cabe anclado en una impar y sin poder borrar nada, de modo
/// que es una inserción pegada al sitio siguiente, que llevan todas las
/// copias. Muere si se repone la regla de la 0.5.3: habría 200 registros y
/// algún registro fundido.
#[test]
fn a_private_insertion_before_a_shared_site_is_written_apart() {
    check_versions();
    let dir = workdir("gate_private_fused");
    let bases = common::lcg_bases(400, 91);
    fs::write(
        dir.join("ref.fa"),
        format!(">c\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    let mut tsv = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for position in (2..=400).step_by(2) {
        let base = bases[position - 1];
        let alternate = if base == b'A' { 'C' } else { 'A' };
        tsv.push_str(&format!(
            "c\t{position}\t{}\t{alternate}\tP\t1\n",
            base as char
        ));
    }
    fs::write(dir.join("sites.tsv"), tsv).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            tsv = "sites.tsv"
            [[populations]]
            id = "P"
            size = 3
            [private]
            indel_mean = 4
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts { records, .. } = gate(&out, 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let private = &scenario["counts"]["private"];
    let placed = private["placed"].as_u64().unwrap();
    assert!(placed > 5, "{private}");
    assert_eq!(private["insertions"].as_u64().unwrap(), placed, "{private}");
    // Cada inserción privada sale en su propio registro, en su ancla impar
    // (varias de copias distintas en la misma ancla, en uno): los registros
    // son los 200 sitios de las posiciones pares, que no cambian, y los de
    // las inserciones. Los únicos fundidos (más de un sitio) son los de
    // varias inserciones en la misma ancla.
    let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let (odd, even): (Vec<&String>, Vec<&String>) = truth
        .iter()
        .partition(|record| record.split('\t').nth(1).unwrap().parse::<usize>().unwrap() % 2 == 1);
    assert_eq!(even.len(), 200, "{truth:?}");
    for record in &even {
        let f: Vec<&str> = record.split('\t').collect();
        assert_eq!((f[3].len(), f[4].len()), (1, 1), "{record}");
    }
    for record in &odd {
        let f: Vec<&str> = record.split('\t').collect();
        assert_eq!(f[3].len(), 1, "{record}");
        assert!(
            f[4].split(',').all(|alternate| alternate.len() > 1),
            "{record}"
        );
    }
    assert!(odd.len() > 5, "{}", odd.len());
    assert_eq!(records, 200 + odd.len());
    let shared_anchor = odd
        .iter()
        .filter(|record| record.split('\t').nth(4).unwrap().contains(','))
        .count();
    assert_eq!(
        scenario["counts"]["vcf_fused_records"].as_u64().unwrap(),
        shared_anchor as u64,
        "{scenario}"
    );
}

/// **Casos límite 69 y 70**: con una referencia de 300 pb y unas 30 privadas
/// por copia en 24 copias, muchas de copias distintas comparten bases y
/// salen en un solo registro multialélico por posición, con la fase de cada
/// copia (`consensus` reconstruye cada una); las de una misma copia nunca
/// comparten bases, y las que no caben se cuentan.
#[test]
fn private_variants_of_different_copies_sharing_bases_make_one_record() {
    check_versions();
    let dir = workdir("gate_private_dense");
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            sequences = [{{ id = "c", length = 300 }}]
            [[populations]]
            id = "P"
            size = 12
            [private]
            snp_mean = 20
            indel_mean = 10
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert_eq!(compared, 12 * 2);
    let written = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert_eq!(written.len(), records);
    let mut positions: Vec<&str> = written
        .iter()
        .map(|r| r.split('\t').nth(1).unwrap())
        .collect();
    positions.dedup();
    assert_eq!(positions.len(), written.len(), "un registro por posición");
    let multiallelic = written
        .iter()
        .filter(|r| r.split('\t').nth(4).unwrap().contains(','))
        .count();
    assert!(multiallelic > 20, "{multiallelic}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        scenario["counts"]["private"]["placed"].as_u64().unwrap() > 400,
        "{scenario}"
    );
}

/// **Casos límite 67 y 68: las privadas frente a los estructurales**, con
/// las reglas de la entrega 6 y sin código nuevo. En dos pasos: el primero,
/// sin estructurales, da dónde caen las privadas de cada copia (no dependen
/// de los estructurales); el segundo pone estructurales en lista sobre
/// ellas:
///
/// - una deleción de `I1` copia 1 sobre una privada suya (`p`): se anula y
///   se cuenta, y su registro desaparece;
/// - una deleción de `I2` copia 1 sobre una privada de `I1` copia 1 (`q`):
///   su registro sale y `I2` copia 1 lleva `*`;
/// - una duplicación en tándem de `I2` copia 2 con una privada suya dentro
///   del cuerpo (`r`): se copia con él (la secuencia insertada lleva su
///   alelo) y sigue en su registro;
/// - otra con una privada suya en la última base del cuerpo (`s`): se anula
///   y lo insertado lleva la base de la referencia.
///
/// `consensus` reconstruye cada copia y `norm` no cambia nada.
#[test]
fn private_variants_under_structurals_follow_the_entrega_6_rules() {
    check_versions();
    let dir = workdir("gate_private_structural");
    let bases = common::lcg_bases(6000, 123);
    fs::write(
        dir.join("ref.fa"),
        format!(">c\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    let config = format!(
        r#"
        seed = "{SEED}"
        [reference]
        fasta = "ref.fa"
        [[populations]]
        id = "P"
        individual_ids = ["I1", "I2"]
        [private]
        snp_mean = 12
        [output]
        haplotypes = true
        "#
    );
    fs::write(dir.join("first.toml"), &config).unwrap();
    let first = dir.join("first");
    run_ok(&dir.join("first.toml"), &first, 1);
    // Privadas que lleva una sola copia, por copia (columna × 2 + copia).
    let mut sole: BTreeMap<usize, Vec<(usize, u8)>> = BTreeMap::new();
    for record in vcf_records(&read_gz(&first.join("truth.vcf.gz"))) {
        let (_, pos, _, alternates, genotypes) = fields(&record);
        let carriers: Vec<usize> = genotypes
            .iter()
            .enumerate()
            .flat_map(|(column, gt)| {
                gt.split('|')
                    .enumerate()
                    .filter(|(_, a)| *a != "0")
                    .map(move |(copy, _)| column * 2 + copy)
            })
            .collect();
        if let [copy] = carriers[..] {
            sole.entry(copy).or_default().push((pos, alternates[0][0]));
        }
    }
    let pick = |copy: usize, after: usize| -> (usize, u8) {
        *sole[&copy]
            .iter()
            .find(|(pos, _)| *pos >= after && *pos < 5700)
            .unwrap_or_else(|| panic!("no private of copy {copy} after {after}"))
    };
    let (p, _) = pick(0, 200);
    let (r, r_alt) = pick(3, p + 300);
    let (q, _) = pick(0, r + 300);
    let (s, _) = pick(3, q + 300);
    // Anclas con la última base del cuerpo distinta (F1-EST-06), base 0.
    let anchor = |low: usize, high: usize, length: usize| {
        (low..=high)
            .find(|a| bases[*a] != bases[a + length])
            .expect("an anchor with distinct bases")
    };
    let p_anchor = anchor(p - 30, p - 1, 50);
    let q_anchor = anchor(q - 30, q - 1, 50);
    let r_anchor = anchor(r - 30, r - 1, 60);
    let s_length = (50..80)
        .find(|length| bases[s - length] != bases[s])
        .expect("a length");
    let s_anchor = s - s_length;
    fs::write(
        dir.join("sv.tsv"),
        format!(
            "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
             I1\t1\tc\t{}\tDEL\t50\t.\n\
             I2\t1\tc\t{}\tDEL\t50\t.\n\
             I2\t2\tc\t{}\tDUP\t60\t2\n\
             I2\t2\tc\t{}\tDUP\t{s_length}\t2\n",
            p_anchor + 1,
            q_anchor + 1,
            r_anchor + 1,
            s_anchor + 1
        ),
    )
    .unwrap();
    fs::write(
        dir.join("second.toml"),
        config.replace("[output]", "[structural]\nlist = \"sv.tsv\"\n[output]"),
    )
    .unwrap();
    let out = dir.join("second");
    run_ok(&dir.join("second.toml"), &out, 1);
    let GateCounts { compared, .. } = gate(&out, 2);
    assert_eq!(compared, 2 * 2);
    let written = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    let small_at = |pos: usize| {
        written
            .iter()
            .map(|r| fields(r))
            .find(|(_, at, _, _, _)| *at == pos)
            .filter(|(_, _, reference, _, _)| reference.len() == 1)
    };
    let structural_at = |pos: usize| {
        written
            .iter()
            .find(|r| r.contains("SVTYPE=DUP") && fields(r).1 == pos)
            .map(|r| fields(r))
            .unwrap()
    };
    // p y s: anuladas en su copia, que era la única que las llevaba.
    assert!(small_at(p).is_none(), "p {}", p + 1);
    assert!(small_at(s).is_none(), "s {}", s + 1);
    // q: el registro sale, con `*` en I2 copia 1.
    let (_, _, _, alternates, genotypes) = small_at(q).expect("q");
    assert_eq!(genotypes[0], "1|0");
    let star = alternates.iter().position(|a| a == b"*").unwrap() + 1;
    assert_eq!(genotypes[1], format!("{star}|0"));
    // r: sigue en su registro y se copia con el cuerpo.
    let (_, _, _, _, genotypes) = small_at(r).expect("r");
    assert_eq!(genotypes[1], "0|1");
    let (_, _, _, inserted, _) = structural_at(r_anchor);
    assert_eq!(inserted[0][r - r_anchor], r_alt);
    // s: lo insertado acaba con la base de la referencia.
    let (_, _, _, inserted, _) = structural_at(s_anchor);
    assert_eq!(*inserted[0].last().unwrap(), bases[s]);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert!(
        scenario["counts"]["structural"]["small_alleles_cancelled"]
            .as_u64()
            .unwrap()
            >= 2,
        "{scenario}"
    );
}

/// La referencia de 400 pb de la reproducción del revisor de la entrega 7.
const ANCHOR_REFERENCE: &str = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACTACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATT";

/// El escenario de la reproducción: una deleción de 60 pb de `I1` copia 1
/// anclada en la base 150, y `records`, el cuerpo del VCF de genotipos
/// suministrado (de `I1` a `I4`); `extra_section` añade secciones a la
/// configuración. Pasa la puerta.
fn anchor_case(name: &str, records: &str, extra_section: &str) -> std::path::PathBuf {
    let dir = workdir(name);
    fs::write(dir.join("ref.fa"), format!(">chr1\n{ANCHOR_REFERENCE}\n")).unwrap();
    fs::write(
        dir.join("genotypes.vcf"),
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\tI3\tI4\n\
             {records}"
        ),
    )
    .unwrap();
    fs::write(
        dir.join("sv.tsv"),
        "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\nI1\t1\tchr1\t150\tDEL\t60\t.\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            "seed = \"{SEED}\"\n[reference]\nfasta = \"ref.fa\"\n[snvs]\ngenotypes = \"genotypes.vcf\"\n\
             [[populations]]\nid = \"P\"\nindividual_ids = [\"I1\", \"I2\", \"I3\", \"I4\"]\n\
             [structural]\nlist = \"sv.tsv\"\n{extra_section}[output]\nhaplotypes = true\n"
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { compared, .. } = gate(&out, 2);
    assert_eq!(compared, 4 * 2);
    out
}

/// Las líneas de registro de la verdad que empiezan por `prefix`.
fn records_starting(out: &Path, prefix: &str) -> Vec<String> {
    vcf_records(&read_gz(&out.join("truth.vcf.gz")))
        .into_iter()
        .filter(|r| r.starts_with(prefix))
        .collect()
}

/// El SNP suministrado de `I1` copia 1 en el ancla de su deleción.
const ANCHOR_SNP: &str = "chr1\t150\t.\tC\tA\t.\t.\t.\tGT\t1|0\t0|0\t0|0\t0|0\n";

/// **Hallazgo medio de la revisión de la entrega 7, con privadas**: una
/// privada de `I4` en la base 149, pegada al ancla de la deleción de `I1`
/// copia 1, no le quita a esa copia el SNP suministrado del ancla (`150
/// C>A 1|0`): ninguna copia puede llevar a la vez una inserción en la 149 y
/// un sitio en la 150, así que el escritor no los junta y el envoltorio
/// tampoco. A esta semilla la privada cae en la 149 (se comprueba). Muere si
/// el envoltorio une todo lo adyacente.
#[test]
fn a_private_next_to_a_structural_anchor_keeps_the_anchor_snp() {
    check_versions();
    let out = anchor_case(
        "gate_anchor_private",
        ANCHOR_SNP,
        "[private]\nsnp_mean = 40\n",
    );
    assert_eq!(
        records_starting(&out, "chr1\t149\t"),
        ["chr1\t149\t.\tA\tT\t.\tPASS\t.\tGT\t0|0\t0|0\t0|0\t0|1"]
    );
    assert_eq!(
        records_starting(&out, "chr1\t150\t.\tC\tA\t"),
        ["chr1\t150\t.\tC\tA\t.\tPASS\t.\tGT\t1|0\t0|0\t0|0\t0|0"]
    );
}

/// **El mismo hallazgo sin privadas**, que ya ocurría en la entrega 6: un
/// SNP suministrado de `I4` copia 2 en la 149 no le quita a `I1` copia 1 el
/// SNP de su ancla. Muere si el envoltorio une todo lo adyacente.
#[test]
fn an_adjacent_snp_of_another_copy_keeps_the_anchor_snp() {
    check_versions();
    let out = anchor_case(
        "gate_anchor_supplied",
        &format!("chr1\t149\t.\tA\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t0|1\n{ANCHOR_SNP}"),
        "",
    );
    assert_eq!(
        records_starting(&out, "chr1\t150\t.\tC\tA\t"),
        ["chr1\t150\t.\tC\tA\t.\tPASS\t.\tGT\t1|0\t0|0\t0|0\t0|0"]
    );
}

/// **Lo que sí une el envoltorio por adyacencia** (F1-EST-06): `I4` copia 2
/// lleva una inserción anclada en la 149 y un SNP en la 150, de modo que el
/// envoltorio une esos dos loci; `I3` copia 1 lleva un SNP en la 149. `I1`
/// copia 1 lleva la misma inserción y la deleción anclada en la 150: la
/// inserción cae en el envoltorio de la deleción, y se anula y se cuenta.
/// Hasta la versión 0.5.3 el escritor juntaba en un registro la inserción y
/// el SNP de `I4` (caso límite 18), y la anulación hacía falta: conservada
/// dentro de ese registro, `bcftools consensus` 1.24 se saltaba la deleción
/// («overlaps with another variant»; comprobado al corregir la revisión de
/// la entrega 7). Desde la 0.6.0 los escribe separados, y el envoltorio
/// conserva la unión para que lo anulado, y por tanto los haplotipos, no
/// cambien (entrega 13). El registro de la 149 acaba
/// igual con las dos reglas del escritor: la prueba no las distingue (eso
/// lo hacen las del caso límite 18). Muere si el envoltorio deja de unir
/// esos loci.
#[test]
fn an_insertion_joined_with_the_anchor_site_is_cancelled() {
    check_versions();
    let out = anchor_case(
        "gate_anchor_joined",
        "chr1\t149\t.\tA\tAGG,G\t.\t.\t.\tGT\t1|0\t0|0\t2|0\t0|1\n\
         chr1\t150\t.\tC\tA\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t0|1\n",
        "",
    );
    let fused = records_starting(&out, "chr1\t149\t");
    assert_eq!(fused.len(), 1, "{fused:?}");
    assert!(fused[0].ends_with("\t0|0\t0|0\t2|0\t0|1"), "{fused:?}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    assert_eq!(
        scenario["counts"]["structural"]["small_alleles_cancelled"],
        1
    );
}

/// **Caso límite 105** (F1-SNV-07, escritura con la forma 2; decisión del
/// responsable del 14/11/2026). Dos cambios sin normalizar de una copia en
/// loci distintos cuya combinación se alinea a la izquierda de los dos, con
/// un registro de otra copia en ese tramo, ya escrito cuando llega el
/// fundido. Las dos reproducciones del planteamiento de los pendientes
/// (sección 2.5), una por secuencia:
///
/// - `chr1` (`GACCTG…`): `S2` lleva `1 G>T`; la copia 1 de `S1`, `2 A>C` y
///   `3 CC>C`, que juntas son `1 GA>G`;
/// - `chr2` (`CAATTG…`): `S2` lleva `2 A>G`; la copia 1 de `S1`, `4 T>A` y
///   `5 T>TT`, que juntas son una `A` más en la tirada, `1 C>CA` (los dos
///   cambios solo son adyacentes una vez alineados).
///
/// Hasta la entrega 9 cada una abortaba `gps run` con «defecto interno: un
/// registro normalizado … pisa uno ya escrito» (comprobado con el binario de
/// 0.3.0, cada secuencia por separado). Ahora sale un registro por secuencia
/// y pasa la puerta externa; los haplotipos se comprueban además a mano.
#[test]
fn unnormalized_changes_of_one_copy_that_align_left_of_a_written_record_pass_the_gate() {
    check_versions();
    let dir = workdir("gate_unnormalized_left_of_written");
    fs::write(
        dir.join("ref.fa"),
        ">chr1\nGACCTGCATGCATTGACGTA\n>chr2\nCAATTGCATGACGTAGCTAG\n",
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=20>\n##contig=<ID=chr2,length=20>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t1\t.\tG\tT\t.\t.\t.\tGT\t0|0\t1|0\n\
         chr1\t2\t.\tA\tC\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr1\t3\t.\tCC\tC\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr2\t2\t.\tA\tG\t.\t.\t.\tGT\t0|0\t1|0\n\
         chr2\t4\t.\tT\tA\t.\t.\t.\tGT\t1|0\t0|0\n\
         chr2\t5\t.\tT\tTT\t.\t.\t.\tGT\t1|0\t0|0\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            genotypes = "gt.vcf"
            [[populations]]
            id = "P"
            individual_ids = ["S1", "S2"]
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 2);
    let haplotypes = fasta_records(&fs::read_to_string(out.join("haplotypes/S1.fa")).unwrap());
    assert_eq!(haplotypes["S1#1#chr1"].concat(), "GCCTGCATGCATTGACGTA");
    assert_eq!(haplotypes["S1#1#chr2"].concat(), "CAAATTGCATGACGTAGCTAG");
    assert_eq!(
        vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
        [
            "chr1\t1\t.\tGA\tG,TA\t.\tPASS\t.\tGT\t1|0\t2|0",
            "chr2\t2\t.\tA\tAA,G\t.\tPASS\t.\tGT\t1|0\t2|0",
        ]
    );
}

/// **Caso límite 105, de punta a punta con la retención imprescindible.**
/// Desde la revisión de la versión 0.5.0 las dos reproducciones de arriba
/// salen bien también sin retener; la búsqueda adversarial corta de
/// `src/vcf.rs` solo encuentra un caso que la sigue necesitando, el 10800:
/// un locus que llega y se funde con un registro pendiente. Es este,
/// copiado tal cual: la referencia de 36 bases, 13 cambios de la forma 2
/// (casi todos sin normalizar) y 3 de la forma 3, en cuatro individuos.
/// Sin retención, `gps run` se detiene con «defecto interno: un registro
/// normalizado en chr1:20 pisa uno ya escrito»; con ella, salen los siete
/// registros que la búsqueda comprueba (normalizados, sin pisarse y que
/// reconstruyen cada copia), y pasan la puerta externa. Muere si `run.rs`
/// no retiene o no calcula la retención con `supplied::held_positions`.
/// Delante va una secuencia `chr0` sin cambios, para que la retención tenga
/// que ir por secuencia: muere también si se toma la de la primera.
#[test]
fn the_case_that_still_needs_the_hold_is_written_and_passes_the_gate() {
    check_versions();
    let dir = workdir("gate_hold_case_10800");
    fs::write(
        dir.join("ref.fa"),
        ">chr0\nACGTTGCAACGTAGCTAGCTAGGATCCATGCA\n>chr1\nCTCTCTGTATAAGGGTGTCACACAACACACGCGCGC\n",
    )
    .unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr0,length=32>\n##contig=<ID=chr1,length=36>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\tS3\n\
         chr1\t3\t.\tCT\tC\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\n\
         chr1\t4\t.\tTCTG\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|1\t0|0\n\
         chr1\t14\t.\tGG\tG\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\n\
         chr1\t17\t.\tGTC\tTTC\t.\t.\t.\tGT\t0|0\t0|0\t1|0\t0|0\n\
         chr1\t17\t.\tG\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|0\n\
         chr1\t18\t.\tT\tTGG\t.\t.\t.\tGT\t0|0\t0|0\t1|0\t0|0\n\
         chr1\t19\t.\tC\tT\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|0\n\
         chr1\t22\t.\tACA\tA\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|0\n\
         chr1\t24\t.\tA\tC\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\n\
         chr1\t25\t.\tA\tAA\t.\t.\t.\tGT\t0|1\t0|0\t0|0\t0|0\n\
         chr1\t30\t.\tC\tCT\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|0\n\
         chr1\t31\t.\tG\tC\t.\t.\t.\tGT\t0|0\t0|0\t1|0\t0|0\n\
         chr1\t34\t.\tCGC\tC\t.\t.\t.\tGT\t0|0\t0|0\t0|0\t1|0\n",
    )
    .unwrap();
    fs::write(
        dir.join("changes.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         S1\t1\tchr1\t3\tC\tT\n\
         S1\t1\tchr1\t20\tA\tC\n\
         S3\t2\tchr1\t35\tG\tGA\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            genotypes = "gt.vcf"
            changes = "changes.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["S0", "S1", "S2", "S3"]
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 7);
    assert_eq!(
        vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
        [
            "chr1\t3\t.\tCTCTG\tCCTG,CT,TTCTG\t.\tPASS\t.\tGT\t0|1\t3|0\t0|2\t0|0",
            "chr1\t12\t.\tAG\tA\t.\tPASS\t.\tGT\t0|1\t0|0\t0|0\t0|0",
            "chr1\t17\t.\tGTC\tTTGGC,TTT\t.\tPASS\t.\tGT\t0|0\t0|0\t1|0\t2|0",
            "chr1\t20\t.\tACA\tA,ACAC,CCA\t.\tPASS\t.\tGT\t0|2\t3|0\t0|0\t1|0",
            "chr1\t30\t.\tC\tCT\t.\tPASS\t.\tGT\t0|0\t0|0\t0|0\t1|0",
            "chr1\t31\t.\tG\tC\t.\tPASS\t.\tGT\t0|0\t0|0\t1|0\t0|0",
            "chr1\t33\t.\tGCG\tG,GCGA\t.\tPASS\t.\tGT\t0|0\t0|0\t0|0\t1|2",
        ]
    );
}

/// Escribe en `dir` la referencia `bases` (una secuencia, `chr1`), el
/// fichero de entrada `input` con nombre `file` y una configuración con
/// microsatélites que desliza (`mean_steps = 1`), haplotipos y la clave
/// `key` de `[snvs]`; lo ejecuta con la semilla `seed` y devuelve la salida.
fn run_repeat_case(
    dir: &Path,
    bases: &str,
    (key, file, input): (&str, &str, &str),
    min_copies: &str,
    seed: &str,
) -> std::path::PathBuf {
    fs::write(dir.join("ref.fa"), format!(">chr1\n{bases}\n")).unwrap();
    fs::write(dir.join(file), input).unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{seed}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            {key} = "{file}"
            [[populations]]
            id = "P"
            individual_ids = ["S0", "S1"]
            [microsatellites]
            mean_steps = 1.0
            {min_copies}
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    out
}

/// **Caso límite 114, con la forma 2** (hallazgo medio de la revisión de la
/// entrega 9; ya pasaba en 0.3.0). Un genotipo sin normalizar,
/// `chr1 24 TCT>TCC` en `S1`, cuyo `REF` empieza dentro del tracto `(TC)n`
/// y cuyo cambio está en su última base, entre dos microsatélites que
/// deslizan. Su registro normalizado empieza a la derecha del primer
/// microsatélite, que por eso se escribía; después el segundo microsatélite
/// se funde con él, y un registro con microsatélite no se normaliza: empieza
/// donde empieza el grupo en bruto del genotipo, a la izquierda de lo ya
/// escrito, y `gps run` se detenía con «defecto interno» (comprobado con los
/// binarios de 0.3.0 y 0.3.1). Ahora no se escribe ningún registro que
/// acabe después del inicio en bruto de un grupo pendiente o del locus que
/// llega, y sale un solo registro con los dos microsatélites, que pasa la
/// puerta externa.
#[test]
fn a_supplied_genotype_fused_with_a_repeat_does_not_overwrite_a_written_record() {
    check_versions();
    let dir = workdir("gate_repeat_fusion_form2");
    let out = run_repeat_case(
        &dir,
        "CGCCGCTGTGATCTCTCTCTCTCTCTTATATATATATATACCGGAGTCAGT",
        (
            "genotypes",
            "gt.vcf",
            "##fileformat=VCFv4.2\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\n\
             chr1\t24\t.\tTCT\tTCC\t.\t.\t.\tGT\t0|0\t1|0\n",
        ),
        "",
        SEED,
    );
    let GateCounts {
        records, repeats, ..
    } = gate(&out, 2);
    assert_eq!((records, repeats), (1, 1));
    let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
    assert!(
        truth[0].starts_with("chr1\t11\t.\tATCTCTCTCTCTCTCTTATATATATATATA\t"),
        "{truth:?}"
    );
    assert!(truth[0].contains("RN=2,2;"), "{truth:?}");
}

/// **Caso límite 114, con la forma 3**: dos cambios normalizados de copias
/// distintas, `S0 8 CCGGG>C` y `S1 7 TC>T`, que comparten bases y forman un
/// locus compuesto; [`build_fixed`] reescribe cada copia sobre todo su
/// tramo (7-12), que empieza en la última base del tracto `(AT)n` y a la
/// izquierda del registro normalizado (8). Con el `(GA)n` del final, la
/// fusión empezaba en 7 y pisaba el registro ya escrito del primer
/// microsatélite. Fallaba con las semillas 2, 4 y 5 (comprobado con los
/// binarios de 0.3.0 y 0.3.1); ahora las tres dan un solo registro que pasa
/// la puerta externa.
///
/// [`build_fixed`]: genome_population_simulator::supplied::build_fixed
#[test]
fn compound_supplied_changes_fused_with_a_repeat_do_not_overwrite_a_written_record() {
    check_versions();
    for seed in [2_u64, 4, 5] {
        let dir = workdir(&format!("gate_repeat_fusion_form3_{seed}"));
        let out = run_repeat_case(
            &dir,
            "GATATATCCGGGGAGAGAG",
            (
                "changes",
                "ch.tsv",
                "individual\tcopy\tcontig\tposition\tref\talt\n\
                 S0\t1\tchr1\t8\tCCGGG\tC\n\
                 S1\t1\tchr1\t7\tTC\tT\n",
            ),
            "min_copies = [5, 3, 3, 3, 3, 3]",
            &format!("{seed:064x}"),
        );
        let GateCounts {
            records, repeats, ..
        } = gate(&out, 2);
        assert_eq!((records, repeats), (1, 1), "seed {seed}");
        let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
        assert!(
            truth[0].starts_with("chr1\t1\t.\tGATATATCCGGGGAGAGA\t"),
            "seed {seed}: {truth:?}"
        );
    }
}

/// **Caso límite 115** (F1-SNV-07; hallado en la búsqueda larga de la
/// revisión de la entrega 9, decidido por el responsable el 14/11/2026: se
/// retiene la forma 3 como la 2). Cambios **normalizados** de la forma 3:
/// `S2` lleva en su copia 1 una inserción y una deleción en la misma ancla
/// (`10 G>GGC` y `10 GGGC>G`), que se reúnen en un locus y se combinan en
/// la deleción de una `G` de la tirada, sin normalizar; y `5 A>G`, que
/// alarga esa tirada por la izquierda. Juntos son `4 GA>G`, a la izquierda
/// de los dos, donde `S1` lleva `4 G>A` en su copia 2, que ya estaba
/// escrito: `gps run` se detenía con «defecto interno … chr1:4» (también en
/// 0.3.0). Ahora sale un registro en la 4 y pasa la puerta externa.
#[test]
fn normalized_changes_that_combine_unnormalized_pass_the_gate() {
    check_versions();
    let dir = workdir("gate_form3_combined_left");
    fs::write(dir.join("ref.fa"), ">chr1\nAGAGAGGGGGGGCTCTCT\n").unwrap();
    fs::write(
        dir.join("ch.tsv"),
        "individual\tcopy\tcontig\tposition\tref\talt\n\
         S1\t2\tchr1\t4\tG\tA\n\
         S2\t1\tchr1\t5\tA\tG\n\
         S2\t1\tchr1\t10\tGGGC\tG\n\
         S2\t1\tchr1\t10\tG\tGGC\n",
    )
    .unwrap();
    fs::write(
        dir.join("config.toml"),
        format!(
            r#"
            seed = "{SEED}"
            [reference]
            fasta = "ref.fa"
            [snvs]
            changes = "ch.tsv"
            [[populations]]
            id = "P"
            individual_ids = ["S0", "S1", "S2"]
            [output]
            haplotypes = true
            "#
        ),
    )
    .unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 1);
    let GateCounts { records, .. } = gate(&out, 2);
    assert_eq!(records, 1);
    let haplotypes = fasta_records(&fs::read_to_string(out.join("haplotypes/S2.fa")).unwrap());
    assert_eq!(haplotypes["S2#1#chr1"].concat(), "AGAGGGGGGGGCTCTCT");
    assert_eq!(
        vcf_records(&read_gz(&out.join("truth.vcf.gz"))),
        ["chr1\t4\t.\tGA\tAA,G\t.\tPASS\t.\tGT\t0|0\t0|1\t2|0"]
    );
}

/// **Cambios suministrados de una copia que se combinan a través de un
/// estructural suyo** (hallazgo grave de la revisión de la versión 0.5.0;
/// los casos de su guion de reproducción, en las dos formas). Una `T` en la
/// 200, diez `A` (201..210) y `CCGT`. La copia 1 de `I1` y la de `I2` llevan
/// el SNP `210 A>C` y, en el locus de al lado, una `C` menos: en la forma 3,
/// normalizados, `211 CCG>C` y `211 C>CG` (una deleción y una inserción en
/// la misma ancla, el patrón del caso límite 115); en la forma 2, el
/// genotipo `211 CC>C` sin normalizar. Juntos son una `A` menos de la
/// tirada, que la verdad escribe `200 TA>T`, diez bases a la izquierda de
/// los dos. La copia 1 de `I1` lleva además un estructural de la lista en el
/// tramo que cruza la combinación: una inserción anclada en mitad de la
/// tirada o en la base que borra la combinación, una duplicación con el
/// ancla en la tirada o una deleción que acaba dentro de ella.
///
/// El envoltorio alineaba cada sitio por separado (210..213) y no veía el
/// registro combinado: la verdad salía con `200 TA>T` y el estructural en
/// la misma copia, y `bcftools consensus` no rehacía su haplotipo (la
/// deleción, en vez de eso, detenía `gps run` con un defecto interno). Ahora
/// el estructural anula en su copia los dos cambios (dos alelos anulados),
/// y la de `I2`, sin estructural, sigue con su registro combinado. Muere si
/// el tramo de cada locus no empieza donde empieza la combinación: con la
/// red del escritor, `gps run` se detiene; sin ella, falla la puerta externa.
#[test]
fn supplied_changes_combining_across_a_structural_of_their_copy_pass_the_gate() {
    check_versions();
    let dir = workdir("gate_combined_across_structural");
    let mut bases = random_bases(520, 71);
    bases[139] = b'C'; // ancla de la deleción, distinta de su última base (A)
    bases[199] = b'T';
    bases[200..210].fill(b'A');
    bases[210..214].copy_from_slice(b"CCGT");
    bases[272] = b'G'; // última base del cuerpo de la duplicación, no A
    fs::write(
        dir.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
    )
    .unwrap();
    let mut changes = String::from("individual\tcopy\tcontig\tposition\tref\talt\n");
    for individual in ["I1", "I2"] {
        changes.push_str(&format!(
            "{individual}\t1\tchr1\t210\tA\tC\n\
             {individual}\t1\tchr1\t211\tCCG\tC\n\
             {individual}\t1\tchr1\t211\tC\tCG\n"
        ));
    }
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    fs::write(
        dir.join("gt.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
         chr1\t210\t.\tA\tC\t.\t.\t.\tGT\t1|0\t1|0\n\
         chr1\t211\t.\tCC\tC\t.\t.\t.\tGT\t1|0\t1|0\n",
    )
    .unwrap();
    let structurals = [
        ("ins_middle", "205\tINS\t60\t."),
        ("ins_deleted_base", "201\tINS\t60\t."),
        ("dup", "203\tDUP\t70\t2"),
        ("del", "140\tDEL\t64\t."),
    ];
    let mut runs = 0;
    for (name, row) in structurals {
        fs::write(
            dir.join(format!("sv_{name}.tsv")),
            format!(
                "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\n\
                 I1\t1\tchr1\t{row}\n"
            ),
        )
        .unwrap();
        for (form, key) in [
            ("f3", "changes = \"changes.tsv\""),
            ("f2", "genotypes = \"gt.vcf\""),
        ] {
            let config = dir.join(format!("{name}_{form}.toml"));
            fs::write(
                &config,
                format!(
                    r#"
                    seed = "{SEED}"
                    [reference]
                    fasta = "ref.fa"
                    [snvs]
                    {key}
                    [[populations]]
                    id = "P"
                    individual_ids = ["I1", "I2"]
                    [structural]
                    list = "sv_{name}.tsv"
                    [output]
                    haplotypes = true
                    "#
                ),
            )
            .unwrap();
            let out = dir.join(format!("out_{name}_{form}"));
            run_ok(&config, &out, 1);
            let GateCounts {
                records, compared, ..
            } = gate(&out, 2);
            assert_eq!((records, compared), (2, 4), "{name} {form}");
            let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
            // La deleción borra la 200 en la copia 1 de `I1`: lleva `*`.
            let small = if name == "del" {
                "chr1\t200\t.\tTA\tT,*\t.\tPASS\t.\tGT\t2|0\t1|0"
            } else {
                "chr1\t200\t.\tTA\tT\t.\tPASS\t.\tGT\t0|0\t1|0"
            };
            assert!(
                truth.iter().any(|record| record == small),
                "{name} {form}: {truth:#?}"
            );
            assert_eq!(
                truth
                    .iter()
                    .filter(|record| record.contains("SVTYPE="))
                    .count(),
                1,
                "{name} {form}: {truth:#?}"
            );
            let document: serde_json::Value =
                serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap())
                    .unwrap();
            assert_eq!(
                document["counts"]["structural"]["small_alleles_cancelled"], 2,
                "{name} {form}"
            );
            runs += 1;
        }
    }
    assert_eq!(runs, 8);
}

/// **Una inserción sin normalizar al final del cuerpo de una duplicación
/// invertida, que la verdad ancla dentro, se copia** (hallazgo medio de la
/// revisión de la versión 0.5.0, contra el caso límite 111). Cuerpo que
/// acaba en `…TGG` (1698..1700, base 1) seguido de `C`, y el genotipo de la
/// forma 2 `1699 GG>GGG` en la copia 1 de `I1`: en bruto pone la `G` nueva
/// detrás de la última base del cuerpo, pero la verdad lo escribe `1698
/// T>TG`, anclado dentro. Lo que se copia se decidía sobre el cambio en
/// bruto, y la repetición añadida salía sin la `G`:
///
/// - **simbólica** (ancla 500, 1200 pb, invertida): el hueco de la verdad es
///   el complementario inverso del cuerpo de la copia (caso límite 111), y
///   el haplotipo medía una base menos (4201 en vez de 4202);
/// - **explícita** (ancla 1620, 80 pb, invertida): `consensus` cuadraba igual,
///   pero lo insertado no llevaba la `G` que la verdad pone dentro del
///   cuerpo de la copia.
///
/// Ahora el haplotipo es `ancla, inv(cuerpo de la copia), cuerpo de la
/// copia` y el `ALT` explícito lleva el complementario inverso del cuerpo con
/// la `G`. Muere si se decide sobre el cambio en bruto.
#[test]
fn an_unnormalized_insertion_aligned_inside_an_inverted_body_is_copied() {
    check_versions();
    let mut bases = random_bases(3000, 73);
    bases[499] = b'A'; // ancla de la simbólica
    bases[500] = b'C'; // primera base de su cuerpo
    bases[1619] = b'A'; // ancla de la explícita
    bases[1620] = b'C'; // primera base de su cuerpo
    bases[1697..1701].copy_from_slice(b"TGGC");
    // El cuerpo de la copia: la `G` de más en la tirada de 1698..1699.
    let copy_body = |start: usize| {
        let mut body = bases[start..1700].to_vec();
        body.push(b'G');
        body
    };
    for (name, row, start) in [
        ("symbolic", "500\tDUP\t1200", 500),
        ("explicit", "1620\tDUP\t80", 1620),
    ] {
        let dir = workdir(&format!("gate_inverted_body_end_insertion_{name}"));
        fs::write(
            dir.join("ref.fa"),
            format!(">chr1\n{}\n", String::from_utf8_lossy(&bases)),
        )
        .unwrap();
        fs::write(
            dir.join("gt.vcf"),
            "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tI1\tI2\n\
             chr1\t1699\t.\tGG\tGGG\t.\t.\t.\tGT\t1|0\t0|0\n",
        )
        .unwrap();
        fs::write(
            dir.join("sv.tsv"),
            format!(
                "individual\tcopy\tcontig\tposition\tclass\tlength\tcopies\tsource_contig\t\
                 source_position\torientation\n\
                 I1\t1\tchr1\t{row}\t2\t.\t.\t-\n"
            ),
        )
        .unwrap();
        fs::write(
            dir.join("config.toml"),
            format!(
                r#"
                seed = "{SEED}"
                [reference]
                fasta = "ref.fa"
                [snvs]
                genotypes = "gt.vcf"
                [[populations]]
                id = "P"
                individual_ids = ["I1", "I2"]
                [structural]
                list = "sv.tsv"
                [output]
                haplotypes = true
                "#
            ),
        )
        .unwrap();
        let out = dir.join("out");
        run_ok(&dir.join("config.toml"), &out, 1);
        let GateCounts { records, .. } = gate_with(&out, 2, name == "symbolic");
        assert_eq!(records, 2, "{name}");
        let truth = vcf_records(&read_gz(&out.join("truth.vcf.gz")));
        assert!(
            truth.contains(&"chr1\t1698\t.\tT\tTG\t.\tPASS\t.\tGT\t1|0\t0|0".to_owned()),
            "{name}: {truth:#?}"
        );
        let body = copy_body(start);
        let mut expected = bases[..start].to_vec();
        expected.extend(reverse_complement(&body));
        expected.extend(&body);
        expected.extend(&bases[1700..]);
        let haplotypes = fasta_records(&fs::read_to_string(out.join("haplotypes/I1.fa")).unwrap());
        assert_eq!(
            haplotypes["I1#1#chr1"].concat().as_bytes(),
            &expected[..],
            "{name}"
        );
        if name == "explicit" {
            let duplication = truth.iter().find(|r| r.contains("SVTYPE=DUP")).unwrap();
            let mut alternate = vec![b'A'];
            alternate.extend(reverse_complement(&body));
            assert_eq!(
                duplication.split('\t').nth(4).unwrap().as_bytes(),
                &alternate[..],
                "{duplication}"
            );
        }
    }
}

/// **Con fundadores** (V2-VAL-03): la puerta externa pasa con los
/// fundadores de msprime, triploides, sobre una referencia suministrada con
/// N sueltas y en tramos y minúsculas (los sitios sobre N se descartan), con
/// lo suministrado de la forma 2 (un registro sin normalizar, que retiene el
/// escritor) y de la forma 3 (*indels*), variantes privadas y deleciones
/// por copia. La diversidad es alta, para que haya sitios con varios alelos
/// derivados y sitios descartados por cada motivo salvo el de más de tres
/// alelos, que no se pide.
#[test]
fn founders_pass_the_external_gate() {
    use common::founders::{CONSTANT_MODEL, FoundersCase, founders_config};
    check_versions();
    let dir = workdir("gate_founders");
    let mut bases = random_bases(6000, 2219);
    let mut put = |at: usize, text: &[u8]| bases[at - 1..at - 1 + text.len()].copy_from_slice(text);
    put(3001, b"GTTTTC");
    put(3300, b"TACGGAC");
    let mut fasta = String::from(">chr1\n");
    for (index, base) in bases.iter().enumerate() {
        let base = match index {
            1000..1100 => b'N',
            _ if index % 509 == 0 => b'N',
            4000..4300 => base.to_ascii_lowercase(),
            _ => *base,
        };
        fasta.push(char::from(base));
        if index % 70 == 69 {
            fasta.push('\n');
        }
    }
    fasta.push_str("\n>chr2\n");
    for line in random_bases(2500, 77).chunks(70) {
        fasta.push_str(&String::from_utf8_lossy(line));
        fasta.push('\n');
    }
    fs::write(dir.join("ref.fa"), fasta).unwrap();
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let base = |at: usize| char::from(bases[at - 1]);
    let other = |at: usize| if bases[at - 1] == b'A' { 'G' } else { 'A' };
    let mut genotypes = String::from(
        "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n",
    );
    for at in [200, 2500, 5000] {
        genotypes.push_str(&format!(
            "chr1\t{at}\t.\t{}\t{}\t.\t.\t.\tGT\t0|1|0\t0|0|0\t1|1|1\t0|0|1\n",
            base(at),
            other(at)
        ));
    }
    // Sin normalizar: la deleción de una T en una tira de T.
    genotypes.push_str("chr1\t3004\t.\tTT\tT\t.\t.\t.\tGT\t0|0|0\t1|0|0\t0|0|1\t0|0|0\n");
    fs::write(dir.join("genotypes.vcf"), genotypes).unwrap();
    let changes = "individual\tcopy\tcontig\tposition\tref\talt\n\
         A\t2\tchr1\t3300\tT\tTGC\n\
         D\t3\tchr1\t3301\tACGG\tA\n";
    fs::write(dir.join("changes.tsv"), changes).unwrap();
    let case = FoundersCase {
        ploidy: 3,
        individuals: 4,
        population_size: 1000.0,
        snp_rate: 1e-5,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 6000,
        seed: 190_501,
    };
    let config = founders_config(
        &case,
        "haplotypes = true\n\
         [snvs]\ngenotypes = \"genotypes.vcf\"\nchanges = \"changes.tsv\"\n\
         [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
         [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 400\n",
    )
    .replace(
        "sequences = [{ id = \"chr1\", length = 6000 }, { id = \"chr2\", length = 6000 }]",
        "fasta = \"ref.fa\"",
    )
    .replace("size = 4", "individual_ids = [\"A\", \"B\", \"C\", \"D\"]");
    assert!(config.contains("fasta = \"ref.fa\"") && config.contains("individual_ids"));
    fs::write(dir.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 3);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 3);
    assert_eq!(repeats, 0);
    assert!(records > 300, "{records}");
    assert_eq!(compared, 4 * 3 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let counts = &scenario["founders"]["counts"];
    let discarded = &counts["discarded_sites"];
    assert!(
        discarded["reference_not_acgt"].as_u64().unwrap() > 0,
        "{counts}"
    );
    assert!(discarded["supplied"].as_u64().unwrap() > 0, "{counts}");
    assert!(
        scenario["counts"]["vcf_multiallelic_records"]
            .as_u64()
            .unwrap()
            > 10,
        "{scenario}"
    );
}

/// **Con fundadores autofecundados** (V3-AUT-03, V2-VAL-03): la puerta
/// externa pasa cuando la autofecundación deja homocigotas secuencias cortas
/// en Morgan, con variantes privadas y deleciones por copia encima: `bcftools
/// consensus` de cada copia da su haplotipo. Exige que alguien tenga un tramo
/// homocigoto; que los tramos sean los de la verdad lo comprueba el juez de
/// identidad (`founders_identity.rs`).
#[test]
fn founders_with_selfing_pass_the_external_gate() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, selfed_individuals, with_selfing,
    };
    check_versions();
    let dir = workdir("gate_founders_selfing");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 6,
        population_size: 1000.0,
        snp_rate: 1e-5,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 6000,
        seed: 210_501,
    };
    let config = with_selfing(
        &founders_config(
            &case,
            "haplotypes = true\n\
             [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
             [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 400\n",
        ),
        0.7,
    );
    fs::write(dir.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert!(records > 300, "{records}");
    assert_eq!(compared, 6 * 2 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let individuals = selfed_individuals(&scenario, &case.lengths());
    assert!(
        individuals.iter().any(|i| !i.runs.is_empty()),
        "{individuals:?}"
    );
}

/// **Con tramos a medias** (V3-VAL-24, V3-AUT-03): la puerta externa pasa con
/// *indels*, estructurales y microsatélites ligados, variantes privadas y
/// deleciones por copia, en secuencias largas en Morgan (2 cada una, 10⁻⁴ por
/// base), donde las copias cambian de una a otra del antepasado dentro de las
/// secuencias y los cortes caen también en lo que borra una deleción. Cada
/// copia es un mosaico, y la conversión la resuelve **después** de la
/// autofecundación (V2-CON-06). La prueba exige que haya decenas de
/// secuencias a medias y de *indels*, estructurales, `*` y microsatélites.
///
/// Muere si la conversión va antes de la autofecundación: una copia que toma
/// de una del antepasado una deleción y de la otra, tras el corte, un alelo
/// de dentro de lo borrado llevaría los dos, y gps se detiene o el haplotipo
/// no es el del VCF.
#[test]
fn founders_with_partial_runs_pass_the_external_gate() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, selfed_individuals, with_conversion,
        with_microsatellites, with_selfing,
    };
    check_versions();
    let dir = workdir("gate_founders_partial_runs");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 12,
        population_size: 1000.0,
        snp_rate: 6e-6,
        recombination_rate: 1e-4,
        sequences: 3,
        length: 20_000,
        seed: 280_501,
    };
    let config = with_microsatellites(
        &with_selfing(
            &with_conversion(
                &founders_config(
                    &case,
                    "haplotypes = true\n\
                     [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
                     [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 300\n",
                ),
                3e-6,
                1e-6,
                "insertion_fraction = 0.2\nmin_length = 50\nmax_length = 600",
            ),
            0.7,
        ),
        5e-5,
        "expansion_bias = 0.6\n\
         [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 1500\nmean_extra_copies = 3.0\n\
         [[microsatellites.planted]]\nmotif = \"CA\"\nper_mb = 1000\nmean_extra_copies = 4.0",
    );
    fs::write(dir.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 2);
    assert!(records > 1000, "{records}");
    assert_eq!(compared, 12 * 2 * 3);
    assert!(repeats > 60, "{repeats}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let partial: usize = selfed_individuals(&scenario, &case.lengths())
        .iter()
        .map(|individual| individual.partial_sequences(&case.lengths()))
        .sum();
    assert!(partial > 10, "{partial} secuencias a medias");
    let counts = &scenario["founders"]["counts"];
    assert!(
        counts["converted"]["indels"].as_u64().unwrap() > 50,
        "{counts}"
    );
    assert!(
        counts["converted"]["structurals"].as_u64().unwrap() > 20,
        "{counts}"
    );
    assert!(
        counts["deletion_lost"]["sites"].as_u64().unwrap() > 20,
        "{counts}"
    );
}

/// **Con *indels* y estructurales de los fundadores** (entrega 22,
/// V2-MUT-04/05, V2-CON-01 a 07): la puerta externa pasa cuando parte de los
/// alelos de la genealogía se convierten en *indels* y en estructurales, con
/// lo suministrado de la forma 2, variantes privadas, deleciones por copia
/// del sorteo de `[structural]` y autofecundación encima: `bcftools norm
/// --check-ref e` no se queja y `bcftools consensus` de cada copia da su
/// haplotipo (con `*` donde una deleción de los fundadores borra otro
/// alelo, DA-2). Exige que haya *indels*, estructurales y registros con `*`.
#[test]
fn founders_indels_and_structurals_pass_the_external_gate() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, with_conversion, with_selfing,
    };
    check_versions();
    let dir = workdir("gate_founders_conversion");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 6,
        population_size: 1000.0,
        snp_rate: 6e-6,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 8000,
        seed: 220_501,
    };
    let config = with_selfing(
        &with_conversion(
            &founders_config(
                &case,
                "haplotypes = true\n\
                 [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
                 [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 300\n",
            ),
            3e-6,
            1e-6,
            "insertion_fraction = 0.5\nmin_length = 50\nmax_length = 300",
        ),
        0.5,
    );
    fs::write(dir.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records, compared, ..
    } = gate(&out, 2);
    assert!(records > 300, "{records}");
    assert_eq!(compared, 6 * 2 * 2);
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let converted = &scenario["founders"]["counts"]["converted"];
    assert!(converted["indels"].as_u64().unwrap() > 50, "{converted}");
    assert!(
        converted["structurals"].as_u64().unwrap() > 10,
        "{converted}"
    );
    let truth = common::read_gz(&out.join("truth.vcf.gz"));
    let stars = truth
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter(|line| {
            line.split('\t')
                .nth(4)
                .unwrap()
                .split(',')
                .any(|a| a == "*")
        })
        .count();
    assert!(stars > 0, "no record carries a star");
}

/// **Con microsatélites ligados a la genealogía** (entrega 23, V2-SSR-01 a
/// 04, V2-VAL-03): la puerta externa pasa cuando las repeticiones de los
/// microsatélites salen de la genealogía, con *indels* y estructurales de
/// los fundadores, variantes privadas, deleciones por copia y
/// autofecundación encima: `bcftools norm
/// --check-ref e` no se queja, `bcftools consensus` de cada copia da su
/// haplotipo y cada registro de microsatélite pasa la comprobación propia de
/// sus anotaciones. Exige que haya muchos registros de microsatélite y que
/// la genealogía los haya mutado.
#[test]
fn founders_with_linked_microsatellites_pass_the_external_gate() {
    use common::founders::{
        CONSTANT_MODEL, FoundersCase, founders_config, with_conversion, with_microsatellites,
        with_selfing,
    };
    check_versions();
    let dir = workdir("gate_founders_microsatellites");
    fs::write(dir.join("model.yaml"), CONSTANT_MODEL).unwrap();
    let case = FoundersCase {
        ploidy: 2,
        individuals: 6,
        population_size: 1000.0,
        snp_rate: 6e-6,
        recombination_rate: 1e-5,
        sequences: 2,
        length: 20000,
        seed: 230_501,
    };
    let config = with_microsatellites(
        &with_selfing(
            &with_conversion(
                &founders_config(
                    &case,
                    "haplotypes = true\n\
                     [private]\nsnp_mean = 2.0\nindel_mean = 1.0\n\
                     [structural.deletions]\nmean = 0.5\nmin_length = 50\nmax_length = 300\n",
                ),
                3e-6,
                1e-6,
                "insertion_fraction = 0.5\nmin_length = 50\nmax_length = 300",
            ),
            0.5,
        ),
        5e-5,
        "expansion_bias = 0.6\n\
         [[microsatellites.planted]]\nmotif = \"A\"\nper_mb = 1500\nmean_extra_copies = 3.0\n\
         [[microsatellites.planted]]\nmotif = \"CA\"\nper_mb = 1000\nmean_extra_copies = 4.0\n\
         [[microsatellites.planted]]\nmotif = \"AAT\"\nper_mb = 500\nmean_extra_copies = 2.0",
    );
    fs::write(dir.join("config.toml"), config).unwrap();
    let out = dir.join("out");
    run_ok(&dir.join("config.toml"), &out, 2);
    let GateCounts {
        records,
        compared,
        repeats,
        ..
    } = gate(&out, 2);
    assert!(records > 300, "{records}");
    assert_eq!(compared, 6 * 2 * 2);
    assert!(repeats > 60, "{repeats}");
    let scenario: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("scenario.json")).unwrap()).unwrap();
    let counts = &scenario["founders"]["counts"]["microsatellites"];
    assert!(counts["mutations"].as_u64().unwrap() > 100, "{counts}");
    assert!(
        scenario["founders"]["counts"]["converted"]["indels"]
            .as_u64()
            .unwrap()
            > 50,
        "{scenario}"
    );
}
