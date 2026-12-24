//! **Variantes suministradas por el usuario** (F1-SNV-06 a F1-SNV-09).
//!
//! - **Forma 1 bis** ([`parse_frequency_vcf`]): los sitios de la forma 1 (el
//!   TSV de [`crate::matrix::parse_supplied`]) en un VCF, con la frecuencia
//!   del alternativo en `INFO/AF` (`Number=A`), que vale para todas las
//!   poblaciones salvo las que lleven la suya en `INFO/AF_<población>`. Cada
//!   par `REF`/`ALT` se recorta (sufijo y prefijo comunes, sin perder el
//!   ancla) y se juzga como una fila del TSV: SNP o *indel* anclado de 1 a
//!   49 pb, `REF` igual a la referencia y **normalizado**, o se rechaza
//!   mostrando su forma normal. Equivale a una matriz suministrada.
//! - **Forma 2** ([`parse_genotype_vcf`]): un VCF con genotipos **faseados**
//!   por individuo, cuyos haplotipos se toman tal cual: cada `ALT` que lleva
//!   una copia se le aplica sobre su `REF`, sin exigir que el registro esté
//!   normalizado (la verdad que escribe el propio programa lleva los
//!   microsatélites con ancla y tracto entero, sin recortar) ni la frontera
//!   de 49 pb (un registro fundido puede sumar dos deleciones de una copia;
//!   hasta la entrega 6, un cambio de 50 pb o más no se trata como
//!   estructural). Los individuos se buscan por su nombre y las muestras de
//!   más se ignoran y se anotan.
//! - **Forma 3** ([`parse_changes`]): cambios concretos por individuo y copia
//!   en un TSV `individual, copy, contig, position, ref, alt` (posición base
//!   1 **en coordenadas de la referencia**, como el VCF), sin tope de
//!   tamaño. Cada cambio se juzga como una fila del TSV de la forma 1:
//!   normalizado y de 1 a 49 pb (caso límite 11: desde 50 es estructural).
//!
//! **Genotipos fijados** ([`build_fixed`]). Lo de las formas 2 y 3 se reúne:
//! los cambios (de cualquier copia) cuyos `REF` comparten alguna base forman
//! un locus, de forma transitiva, y en él el alelo de cada copia es el tramo
//! de la referencia con **todos** sus cambios aplicados. Así una copia lleva
//! un solo alelo por locus aunque escriba varios cambios que se tocan (un
//! SNP en el ancla de su inserción, una inserción y una deleción en la misma
//! ancla), y si sus cambios se anulan la copia es la referencia y no lleva
//! alelo alternativo (caso límite 19). Dos cambios de una copia que se pisan
//! se rechazan, y también dos cuyos `REF` se solapan si la posición de
//! alguno es ambigua (ver [`build_fixed`]). Las coordenadas son siempre de
//! la referencia: un cambio escrito después de una inserción de la misma
//! copia cae donde dice su posición en la referencia, desplazado en el
//! haplotipo por lo insertado, y se juzga frente a los tractos con esa misma
//! regla (caso límite 12; el programa viejo mezclaba coordenadas de
//! referencia y vigentes).
//!
//! Los locus fijados no gastan azar: cada individuo copia sus alelos
//! ([`crate::individual`]). Lo generado los evita (F1-SNV-09).
//!
//! **Memoria: en flujo y secuencia a secuencia** (V2-ESC-04, entrega 19). El
//! VCF de la forma 2 no se carga entero: [`read_genotype_vcf`] lo lee línea
//! a línea, con los mismos mensajes de error y en el mismo orden de
//! prioridad que antes, y entrega cada alelo a un [`FixedBuilder`], que
//! reúne en loci los de cada secuencia en cuanto llega la siguiente (si el
//! VCF no viene agrupado por secuencia, se vuelve a leer reuniéndolo todo al
//! final). Así solo se guardan a la vez los portadores de una secuencia, y
//! los loci reunidos guardan el alelo de cada copia empaquetado
//! ([`crate::matrix::FixedAlleles`], un bit por copia en un locus
//! bialélico). La salida es la misma, byte a byte.
//!
//! **Otras fuentes de genotipos por copia.** [`FixedBuilder`] es la entrada
//! de cualquier fuente, no solo del VCF: una que no sea un VCF (los
//! fundadores de la versión 2, que llegan por secuencia con la posición, la
//! base de referencia y los alternativos de cada sitio y el índice del alelo
//! de cada copia) crea el reunidor, le pasa con [`FixedBuilder::push`] un
//! [`FixedAllele`] por cada alternativo que lleve alguna copia, secuencia a
//! secuencia, y lo cierra con [`FixedBuilder::finish`], que devuelve la
//! matriz de loci fijados, sus recuentos y la retención del escritor de la
//! verdad.
//!
//! **Efecto nulo entre loci.** Aquí el efecto nulo se cuenta dentro de un
//! locus. Con cambios normalizados (forma 3) una inserción y una deleción
//! que se anulan comparten siempre el ancla y caen en el mismo locus; con
//! registros sin normalizar de la forma 2 (`11 A>ATG` y `13 GTG>G` en una
//! copia) quedan en loci distintos. La verdad sale bien (el escritor
//! normaliza el segundo registro, que pisa al primero, los funde y la copia
//! queda como la referencia, `0|0`), y desde la entrega 9 también los
//! recuentos (F1-VER-07, caso límite 102): el escritor anota, en cada
//! registro final, las copias que llevaban alelo en sus loci y han quedado
//! como la referencia ([`crate::vcf::TruthStats::net_null_copies`]); se les
//! restan esos loci de `alternate_alleles_per_copy` y se suman a
//! `net_null_copies`. `alternate_alleles_per_copy` sigue contando loci, no
//! registros. No se normalizan los registros de la forma 2 porque mover una
//! deleción a la izquierda puede hacerla chocar con otro cambio de la misma
//! copia.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use crate::matrix::{Draw, FixedAlleles, LOCUS_ALTERNATE_LIMIT, Locus, Matrix, Site, check_row};
use crate::reference::Reference;

/// Cabecera exacta del TSV de cambios por copia (forma 3).
pub const CHANGES_HEADER: &str = "individual\tcopy\tcontig\tposition\tref\talt";

/// Lee un fichero de texto, plano o comprimido con BGZF (`bgzip`).
pub fn read_text(path: &Path) -> Result<String, String> {
    let bytes =
        std::fs::read(path).map_err(|e| format!("no se puede leer {}: {e}", path.display()))?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut text = String::new();
        noodles_bgzf::io::Reader::new(bytes.as_slice())
            .read_to_string(&mut text)
            .map_err(|e| {
                format!(
                    "{}: no se puede descomprimir ({e}); debe ser texto o BGZF (bgzip)",
                    path.display()
                )
            })?;
        Ok(text)
    } else {
        String::from_utf8(bytes).map_err(|_| format!("{}: no es texto UTF-8", path.display()))
    }
}

/// Un fallo al leer una línea de [`TextLines`], con el mensaje de
/// [`read_text`].
#[derive(Debug)]
enum ReadFailure {
    /// No se puede leer o descomprimir: manda sobre todo lo demás.
    Io(String),
    /// La línea no es UTF-8: manda sobre los errores del contenido.
    NotUtf8(String),
}

/// **Las líneas de un fichero de texto, plano o BGZF, leídas en flujo**
/// (V2-ESC-04), con los mensajes de [`read_text`]: lo que antes se leía
/// entero (con los fundadores, un VCF de 6 GB) se lee línea a línea.
struct TextLines {
    reader: Box<dyn BufRead>,
    line: Vec<u8>,
    number: usize,
    path: String,
    bgzf: bool,
}

impl TextLines {
    fn open(path: &Path) -> Result<Self, String> {
        let unreadable = |e: std::io::Error| format!("no se puede leer {}: {e}", path.display());
        let mut file = BufReader::with_capacity(1 << 20, File::open(path).map_err(unreadable)?);
        let bgzf = file
            .fill_buf()
            .map_err(unreadable)?
            .starts_with(&[0x1f, 0x8b]);
        let reader: Box<dyn BufRead> = if bgzf {
            Box::new(noodles_bgzf::io::Reader::new(file))
        } else {
            Box::new(file)
        };
        Ok(Self {
            reader,
            line: Vec::new(),
            number: 0,
            path: path.display().to_string(),
            bgzf,
        })
    }
}

/// Una fuente de líneas: `(número base 1, línea)`, sin el salto.
trait LineSource {
    fn next_line(&mut self) -> Result<Option<(usize, &str)>, ReadFailure>;
}

/// Las líneas de un texto ya leído.
struct TextOf<'a>(std::iter::Enumerate<std::str::Lines<'a>>);

impl LineSource for TextOf<'_> {
    fn next_line(&mut self) -> Result<Option<(usize, &str)>, ReadFailure> {
        Ok(self.0.next().map(|(index, line)| (index + 1, line)))
    }
}

impl LineSource for TextLines {
    fn next_line(&mut self) -> Result<Option<(usize, &str)>, ReadFailure> {
        self.line.clear();
        let read = self.reader.read_until(b'\n', &mut self.line);
        let undecodable = |e: &dyn std::fmt::Display| {
            format!(
                "{}: no se puede descomprimir ({e}); debe ser texto o BGZF (bgzip)",
                self.path
            )
        };
        match read {
            Err(e) if self.bgzf => return Err(ReadFailure::Io(undecodable(&e))),
            Err(e) => {
                return Err(ReadFailure::Io(format!(
                    "no se puede leer {}: {e}",
                    self.path
                )));
            }
            Ok(0) => return Ok(None),
            Ok(_) => {}
        }
        self.number += 1;
        if self.line.last() == Some(&b'\n') {
            self.line.pop();
        }
        match std::str::from_utf8(&self.line) {
            Ok(line) => Ok(Some((self.number, line))),
            // Lo que decía `read_to_string` del lector BGZF.
            Err(_) if self.bgzf => Err(ReadFailure::NotUtf8(undecodable(
                &"stream did not contain valid UTF-8",
            ))),
            Err(_) => Err(ReadFailure::NotUtf8(format!(
                "{}: no es texto UTF-8",
                self.path
            ))),
        }
    }
}

/// Un VCF de frecuencias abierto: las líneas que siguen a la cabecera
/// `#CHROM`, con su número (base 1).
struct Vcf<'a> {
    body: Vec<(usize, &'a str)>,
}

const VCF_COLUMNS: [&str; 8] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
];

fn open_vcf(text: &str) -> Result<Vcf<'_>, String> {
    let mut lines = text.lines().enumerate();
    let mut header = false;
    for (index, raw) in lines.by_ref() {
        let line = raw.trim_end_matches('\r');
        if line.starts_with("##") {
            continue;
        }
        header_samples(line, index + 1)?;
        header = true;
        break;
    }
    if !header {
        return Err(MISSING_HEADER.to_owned());
    }
    let mut body = Vec::new();
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            return Err(header_after_records(index + 1));
        }
        body.push((index + 1, line));
    }
    Ok(Vcf { body })
}

const MISSING_HEADER: &str = "falta la cabecera «#CHROM…» del VCF";

fn header_after_records(line: usize) -> String {
    format!("línea {line}: una línea de cabecera después de los registros")
}

/// Las muestras de la línea `#CHROM` (la `line`, base 1), comprobada.
fn header_samples(header: &str, line: usize) -> Result<Vec<&str>, String> {
    let fields: Vec<&str> = header.split('\t').collect();
    if fields.len() < 8 || fields[..8] != VCF_COLUMNS {
        return Err(format!(
            "línea {line}: se esperaba la cabecera «#CHROM POS ID REF ALT QUAL FILTER INFO» \
             (separada por tabuladores) antes de los registros"
        ));
    }
    if fields.len() > 8 && fields[8] != "FORMAT" {
        return Err(format!(
            "línea {line}: la novena columna de la cabecera debe ser FORMAT"
        ));
    }
    Ok(fields.get(9..).unwrap_or_default().to_vec())
}

/// Las columnas fijas de un registro ya comprobadas: secuencia, posición
/// base 0, `REF` y los `ALT` (vacío si es `.`), en mayúsculas.
struct Fixed<'a> {
    seq: usize,
    pos: usize,
    reference: Vec<u8>,
    alternates: Vec<Vec<u8>>,
    info: &'a str,
}

fn is_acgt(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

/// Comprueba las ocho primeras columnas de un registro: secuencia conocida,
/// posición, `REF` de A/C/G/T igual a la referencia y `ALT` explícitos de
/// A/C/G/T (ni simbólicos, ni `*`, ni rupturas), distintos de `REF`.
///
/// Con `n_anchor` (solo la forma 2, decidido por el responsable el
/// 15/11/2026), la primera base de `REF` puede ser una N si todos los `ALT`
/// empiezan por esa misma N: es el ancla común de un *indel* que la verdad
/// del propio programa alinea hasta una N, y no cambia en ningún alelo. Una
/// N en otra base de `REF`, o que algún `ALT` cambia, sigue rechazándose.
fn fixed_columns<'a>(
    fields: &[&'a str],
    reference: &Reference,
    n_anchor: bool,
) -> Result<Fixed<'a>, String> {
    if fields.len() < 8 {
        return Err(format!(
            "se esperan al menos 8 columnas y hay {}",
            fields.len()
        ));
    }
    let seq = reference
        .index_of(fields[0])
        .ok_or_else(|| format!("la secuencia «{}» no está en la referencia", fields[0]))?;
    let position: usize = fields[1]
        .parse()
        .ok()
        .filter(|position| *position >= 1)
        .ok_or_else(|| format!("posición «{}» inválida", fields[1]))?;
    let pos = position - 1;
    let reference_allele = fields[3].to_ascii_uppercase().into_bytes();
    // 1 si la primera base de `REF` es una N que puede hacer de ancla común.
    let skip = usize::from(n_anchor && reference_allele.first() == Some(&b'N'));
    let n_rule = if n_anchor {
        "una N no puede ser ancla ni SNP, salvo como primera base de REF que todos los ALT \
         conservan"
    } else {
        "una N no puede ser ancla ni SNP"
    };
    if reference_allele.is_empty() || !reference_allele[skip..].iter().all(|b| is_acgt(*b)) {
        return Err(format!(
            "REF «{}» debe ser A, C, G o T ({n_rule})",
            fields[3]
        ));
    }
    // Los `ALT`, antes de comparar `REF` con la referencia: una N de `REF`
    // que algún `ALT` cambia se rechaza por eso, esté o no en la referencia.
    let mut alternates = Vec::new();
    if fields[4] != "." {
        for alternate in fields[4].split(',') {
            let upper = alternate.to_ascii_uppercase().into_bytes();
            if skip == 1 && upper.first() != Some(&b'N') {
                return Err(format!(
                    "ALT «{alternate}» cambia la N de REF «{}» ({n_rule})",
                    fields[3]
                ));
            }
            if upper.is_empty() || !upper[skip..].iter().all(|b| is_acgt(*b)) {
                return Err(format!(
                    "ALT «{alternate}» no admitido: solo alelos explícitos de A, C, G y T (ni \
                     simbólicos, ni «*», ni rupturas)"
                ));
            }
            if upper == reference_allele {
                return Err(format!("ALT «{alternate}» es igual a REF"));
            }
            alternates.push(upper);
        }
    }
    if skip == 1 && alternates.is_empty() {
        return Err(format!("REF «{}» sin ALT: {n_rule}", fields[3]));
    }
    let bases = &reference.sequences[seq].bases;
    let observed = bases.get(pos..pos + reference_allele.len());
    if observed != Some(reference_allele.as_slice()) {
        return Err(format!(
            "REF «{}» no coincide con la referencia en {}:{position} («{}»)",
            fields[3],
            fields[0],
            observed.map_or_else(
                || "fuera de la secuencia".to_owned(),
                |b| String::from_utf8_lossy(b).into_owned()
            )
        ));
    }
    Ok(Fixed {
        seq,
        pos,
        reference: reference_allele,
        alternates,
        info: fields[7],
    })
}

/// Recorta un par `REF`/`ALT` de un registro multialélico: primero el sufijo
/// común y después el prefijo común, dejando al menos una base en cada uno
/// (el ancla de un *indel*). Devuelve la posición desplazada y el par.
fn trim_pair(pos: usize, reference: &[u8], alternate: &[u8]) -> (usize, Vec<u8>, Vec<u8>) {
    let (mut r, mut a) = (reference.to_vec(), alternate.to_vec());
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r.pop();
        a.pop();
    }
    let mut prefix = 0;
    while r.len() - prefix > 1 && a.len() - prefix > 1 && r[prefix] == a[prefix] {
        prefix += 1;
    }
    (pos + prefix, r[prefix..].to_vec(), a[prefix..].to_vec())
}

/// Secuencia, posición base 0, `REF` y `ALT` de un sitio.
type SiteKey = (usize, usize, Vec<u8>, Vec<u8>);

/// **Forma 1 bis**: sitios con frecuencia en un VCF (F1-SNV-06). Las
/// columnas de genotipos, si las hay, no se leen.
pub fn parse_frequency_vcf(
    text: &str,
    reference: &Reference,
    populations: &[String],
) -> Result<Vec<Site>, String> {
    let vcf = open_vcf(text)?;
    let mut by_site: BTreeMap<SiteKey, Vec<f64>> = BTreeMap::new();
    for (line, record) in &vcf.body {
        let at = |detail: String| format!("línea {line} del VCF: {detail}");
        let fields: Vec<&str> = record.splitn(9, '\t').collect();
        let fixed = fixed_columns(&fields, reference, false).map_err(at)?;
        if fixed.alternates.is_empty() {
            continue;
        }
        let info: BTreeMap<&str, &str> = fixed
            .info
            .split(';')
            .filter_map(|field| field.split_once('='))
            .collect();
        let mut per_population = Vec::with_capacity(populations.len());
        for population in populations {
            let key = format!("AF_{population}");
            let (name, values) = match info.get(key.as_str()) {
                Some(values) => (key.as_str(), *values),
                None => ("AF", *info.get("AF").ok_or_else(|| {
                    at(format!(
                        "falta INFO/AF (o INFO/AF_{population}) para la población «{population}»"
                    ))
                })?),
            };
            let values: Vec<f64> = values
                .split(',')
                .map(|value| {
                    value
                        .parse::<f64>()
                        .ok()
                        .filter(|f| f.is_finite() && (0.0..=1.0).contains(f))
                        .ok_or_else(|| at(format!("INFO/{name} «{value}» debe estar en [0, 1]")))
                })
                .collect::<Result<_, _>>()?;
            if values.len() != fixed.alternates.len() {
                return Err(at(format!(
                    "INFO/{name} lleva {} valores y hay {} ALT (uno por ALT)",
                    values.len(),
                    fixed.alternates.len()
                )));
            }
            per_population.push(values);
        }
        let contig = &reference.sequences[fixed.seq].id;
        for (index, alternate) in fixed.alternates.iter().enumerate() {
            let (pos, reference_allele, alternate) =
                trim_pair(fixed.pos, &fixed.reference, alternate);
            check_row(
                &reference.sequences[fixed.seq].bases,
                contig,
                pos,
                &reference_allele,
                &alternate,
            )
            .map_err(at)?;
            let frequencies = per_population.iter().map(|v| v[index]).collect();
            if by_site
                .insert((fixed.seq, pos, reference_allele, alternate), frequencies)
                .is_some()
            {
                return Err(at(format!(
                    "el sitio del ALT {} ya estaba en otro registro",
                    index + 1
                )));
            }
        }
    }
    Ok(by_site
        .into_iter()
        .map(|((seq, pos, reference, alternate), frequencies)| Site {
            seq,
            pos,
            reference,
            alternate,
            frequencies,
        })
        .collect())
}

/// Un alelo suministrado con las copias que lo llevan (índice de copia en
/// todo el escenario: individuo × ploidía + copia).
#[derive(Clone, Debug)]
pub struct FixedAllele {
    pub site: Site,
    pub carriers: Vec<u32>,
    /// De dónde salió, para los mensajes.
    pub origin: Origin,
}

/// El fichero (índice en la lista de fuentes de [`build_fixed`]) y la línea
/// (base 1) de un cambio suministrado. Una fuente sin líneas, como los
/// fundadores de la versión 2, da la línea 0, y los mensajes la nombran solo
/// por la secuencia y la posición (V2-MUT-06).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Origin {
    pub source: usize,
    pub line: usize,
}

/// Lo que se leyó de un VCF de genotipos, para `scenario.json`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GenotypeReport {
    pub records: u64,
    pub alleles: u64,
    /// Muestras del VCF que no son individuos del escenario: no se leen.
    pub ignored_samples: Vec<String>,
}

/// **Forma 2**: un VCF con genotipos faseados por individuo (F1-SNV-07).
/// `individuals` son los del escenario, en el orden de sus columnas: cada
/// uno se busca en el VCF por su nombre (en cualquier orden), y las
/// muestras de más se ignoran y se anotan (decidido por el responsable el
/// 9/11/2026). Cada `GT` lleva `ploidy` alelos separados por `|` (un
/// homocigoto con `/` también vale), sin alelos ausentes. `source` es el
/// índice del fichero en la lista de fuentes.
///
/// Lee un texto ya cargado, con el mismo lector que [`read_genotype_vcf`]
/// usa en flujo; lo usan las pruebas.
pub fn parse_genotype_vcf(
    text: &str,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    source: usize,
) -> Result<(Vec<FixedAllele>, GenotypeReport), String> {
    let mut alleles = Vec::new();
    let mut lines = TextOf(text.lines().enumerate());
    let report = stream_genotypes(
        &mut lines,
        reference,
        individuals,
        ploidy,
        source,
        &mut |allele| {
            alleles.push(allele);
            Flow::Continue
        },
    )
    .map_err(|failure| match failure {
        Failure::Read(e) | Failure::Content(e) => e,
    })?
    .expect("collecting never restarts");
    Ok((alleles, report))
}

/// **Forma 2 en flujo** (V2-ESC-04): lee el VCF de `path` (texto o BGZF)
/// línea a línea, sin cargarlo entero, y entrega cada alelo leído a
/// `builder`, que reúne lo fijado secuencia a secuencia. Devuelve lo leído,
/// o `None` si `builder` pide volver a empezar porque una secuencia que ya
/// cerró vuelve a aparecer ([`FixedBuilder::push`]). Los errores salen con
/// los mismos mensajes y en el mismo orden de prioridad que leyendo antes
/// el fichero entero ([`read_text`]) y comprobándolo después: primero que
/// se pueda leer o descomprimir, después que sea UTF-8, después una línea
/// de cabecera entre los registros y por último el primer registro mal
/// formado. Por eso, tras el primer error, se lee el resto del fichero
/// buscando uno de más prioridad.
pub fn read_genotype_vcf(
    path: &Path,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    source: usize,
    builder: &mut FixedBuilder<'_>,
) -> Result<Option<GenotypeReport>, String> {
    let mut lines = TextLines::open(path)?;
    stream_genotypes(
        &mut lines,
        reference,
        individuals,
        ploidy,
        source,
        &mut |allele| builder.push(allele),
    )
    .map_err(|failure| match failure {
        Failure::Read(e) => e,
        Failure::Content(e) => format!("{}: {e}", path.display()),
    })
}

/// Qué hace el lector de la forma 2 tras entregar un alelo.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Flow {
    Continue,
    /// Volver a leer desde el principio ([`FixedBuilder::push`]).
    Restart,
}

/// Un fallo de la lectura de la forma 2: del fichero (ya con su nombre) o
/// de su contenido (sin él).
enum Failure {
    Read(String),
    Content(String),
}

/// El lector de la forma 2 sobre una fuente de líneas. Ver
/// [`read_genotype_vcf`].
fn stream_genotypes(
    lines: &mut dyn LineSource,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    source: usize,
    sink: &mut dyn FnMut(FixedAllele) -> Flow,
) -> Result<Option<GenotypeReport>, Failure> {
    // Los errores, por orden de prioridad: el primero de lectura sale en
    // cuanto aparece; los demás se guardan hasta el final del fichero.
    let mut not_utf8: Option<String> = None;
    let mut late_header: Option<String> = None;
    let mut first: Option<String> = None;
    // Desde la línea `#CHROM`: las muestras, la columna de cada individuo y
    // lo leído.
    let mut body: Option<(usize, Vec<usize>, GenotypeReport)> = None;
    let mut fields: Vec<(usize, usize)> = Vec::new();
    let mut copy_alleles: Vec<u32> = Vec::new();
    loop {
        let (number, raw) = match lines.next_line() {
            Err(ReadFailure::Io(e)) => return Err(Failure::Read(e)),
            Err(ReadFailure::NotUtf8(e)) => {
                not_utf8.get_or_insert(e);
                continue;
            }
            Ok(None) => break,
            Ok(Some(line)) => line,
        };
        if not_utf8.is_some() {
            continue;
        }
        let line = raw.trim_end_matches('\r');
        let Some((samples, columns, report)) = &mut body else {
            // Antes de la cabecera: tras un error solo se busca uno de
            // lectura.
            if first.is_some() || line.starts_with("##") {
                continue;
            }
            match header_samples(line, number) {
                Err(e) => first = Some(e),
                Ok(samples) => match genotype_columns(&samples, individuals) {
                    Ok(columns) => body = Some(columns),
                    Err(e) => {
                        // Una cabecera entre los registros manda sobre las
                        // muestras repetidas o que faltan: se sigue
                        // buscando, sin leer los registros.
                        first = Some(e);
                        body = Some((samples.len(), Vec::new(), GenotypeReport::default()));
                    }
                },
            }
            continue;
        };
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            late_header.get_or_insert_with(|| header_after_records(number));
            continue;
        }
        if first.is_some() || late_header.is_some() {
            continue;
        }
        let at = |detail: String| format!("línea {number} del VCF: {detail}");
        fields.clear();
        let mut start = 0;
        for (index, byte) in line.bytes().enumerate() {
            if byte == b'\t' {
                fields.push((start, index));
                start = index + 1;
            }
        }
        fields.push((start, line.len()));
        if fields.len() != 9 + *samples {
            first = Some(at(format!(
                "se esperan {} columnas (9 y una por muestra) y hay {}",
                9 + *samples,
                fields.len()
            )));
            continue;
        }
        let field = |index: usize| &line[fields[index].0..fields[index].1];
        let head: Vec<&str> = (0..9).map(field).collect();
        let fixed = match fixed_columns(&head, reference, true) {
            Ok(fixed) => fixed,
            Err(e) => {
                first = Some(at(e));
                continue;
            }
        };
        report.records += 1;
        let Some(gt) = head[8].split(':').position(|key| key == "GT") else {
            first = Some(at("FORMAT no lleva GT".to_owned()));
            continue;
        };
        copy_alleles.clear();
        let mut wrong = None;
        for (individual, column) in individuals.iter().zip(columns.iter()) {
            let value = field(9 + column).split(':').nth(gt).unwrap_or("");
            if let Err(e) = parse_gt(value, ploidy, fixed.alternates.len(), &mut copy_alleles) {
                wrong = Some(at(format!("el genotipo «{value}» de «{individual}»: {e}")));
                break;
            }
        }
        if wrong.is_some() {
            first = wrong;
            continue;
        }
        for (index, alternate) in fixed.alternates.iter().enumerate() {
            let wanted = index as u32 + 1;
            // Con la capacidad justa: con los fundadores, los portadores
            // de una secuencia son cientos de millones.
            let count = copy_alleles
                .iter()
                .filter(|allele| **allele == wanted)
                .count();
            if count == 0 {
                continue;
            }
            let mut carriers = Vec::with_capacity(count);
            carriers.extend(
                copy_alleles
                    .iter()
                    .enumerate()
                    .filter(|(_, allele)| **allele == wanted)
                    .map(|(copy, _)| copy as u32),
            );
            report.alleles += 1;
            let allele = FixedAllele {
                site: Site {
                    seq: fixed.seq,
                    pos: fixed.pos,
                    reference: fixed.reference.clone(),
                    alternate: alternate.clone(),
                    frequencies: Vec::new(),
                },
                carriers,
                origin: Origin {
                    source,
                    line: number,
                },
            };
            if sink(allele) == Flow::Restart {
                return Ok(None);
            }
        }
    }
    if let Some(e) = not_utf8 {
        return Err(Failure::Read(e));
    }
    if let Some(e) = late_header.or(first) {
        return Err(Failure::Content(e));
    }
    match body {
        Some((_, _, report)) => Ok(Some(report)),
        None => Err(Failure::Content(MISSING_HEADER.to_owned())),
    }
}

/// Lo que sale de la línea `#CHROM` de la forma 2: cuántas muestras hay, la
/// columna de muestra de cada individuo del escenario y lo leído, con las
/// muestras ignoradas.
fn genotype_columns(
    samples: &[&str],
    individuals: &[String],
) -> Result<(usize, Vec<usize>, GenotypeReport), String> {
    let mut column_of: BTreeMap<&str, usize> = BTreeMap::new();
    for (column, sample) in samples.iter().enumerate() {
        if column_of.insert(sample, column).is_some() {
            return Err(format!("la muestra «{sample}» está repetida en el VCF"));
        }
    }
    let missing: Vec<&str> = individuals
        .iter()
        .map(String::as_str)
        .filter(|id| !column_of.contains_key(id))
        .collect();
    if !missing.is_empty() {
        return Err(format!(
            "faltan en el VCF los individuos de la configuración [{}]",
            missing.join(", ")
        ));
    }
    let columns = individuals
        .iter()
        .map(|id| column_of[id.as_str()])
        .collect();
    let report = GenotypeReport {
        ignored_samples: samples
            .iter()
            .filter(|sample| !individuals.iter().any(|id| id == *sample))
            .map(|sample| (*sample).to_owned())
            .collect(),
        ..GenotypeReport::default()
    };
    Ok((samples.len(), columns, report))
}

/// Lee un `GT` y añade a `out` el alelo de cada copia.
fn parse_gt(
    value: &str,
    ploidy: usize,
    alternates: usize,
    out: &mut Vec<u32>,
) -> Result<(), String> {
    let unphased = value.contains('/');
    let mut count = 0;
    let first = out.len();
    for allele in value.split(['|', '/']) {
        if allele == "." {
            return Err("tiene un alelo ausente («.»)".to_owned());
        }
        let index: u32 = allele
            .parse()
            .ok()
            .filter(|index| *index as usize <= alternates)
            .ok_or_else(|| format!("el alelo «{allele}» no es 0 ni el número de un ALT"))?;
        out.push(index);
        count += 1;
    }
    if count != ploidy {
        return Err(format!(
            "lleva {count} alelos y la ploidía del escenario es {ploidy}"
        ));
    }
    if unphased && out[first..].iter().any(|allele| *allele != out[first]) {
        return Err("no está faseado (usa «|» entre los alelos)".to_owned());
    }
    Ok(())
}

/// **Forma 3**: cambios por individuo y copia en un TSV (F1-SNV-08),
/// cabecera [`CHANGES_HEADER`], `copy` de 1 a la ploidía y `position` base 1
/// en la referencia. `source` es el índice del fichero en la lista de
/// fuentes.
pub fn parse_changes(
    text: &str,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    source: usize,
) -> Result<Vec<FixedAllele>, String> {
    let mut lines = text.lines().enumerate();
    match lines.next() {
        Some((_, header)) if header.trim_end_matches('\r') == CHANGES_HEADER => {}
        _ => {
            return Err(format!(
                "la primera línea del TSV de cambios debe ser «{}»",
                CHANGES_HEADER.replace('\t', "<tab>")
            ));
        }
    }
    let column_of: BTreeMap<&str, usize> = individuals
        .iter()
        .enumerate()
        .map(|(column, id)| (id.as_str(), column))
        .collect();
    let mut changes = Vec::new();
    for (index, raw) in lines {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let at = |detail: String| format!("línea {} del TSV de cambios: {detail}", index + 1);
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 6 {
            return Err(at("se esperan 6 columnas".to_owned()));
        }
        let column = *column_of.get(fields[0]).ok_or_else(|| {
            at(format!(
                "el individuo «{}» no está en la configuración",
                fields[0]
            ))
        })?;
        let copy: usize = fields[1]
            .parse()
            .ok()
            .filter(|copy| (1..=ploidy).contains(copy))
            .ok_or_else(|| {
                at(format!(
                    "copy «{}» debe estar entre 1 y {ploidy}",
                    fields[1]
                ))
            })?;
        let seq = reference.index_of(fields[2]).ok_or_else(|| {
            at(format!(
                "la secuencia «{}» no está en la referencia",
                fields[2]
            ))
        })?;
        let pos = fields[3]
            .parse::<usize>()
            .ok()
            .filter(|position| *position >= 1)
            .ok_or_else(|| at(format!("posición «{}» inválida", fields[3])))?
            - 1;
        let (reference_allele, alternate) = (fields[4].as_bytes(), fields[5].as_bytes());
        check_row(
            &reference.sequences[seq].bases,
            fields[2],
            pos,
            reference_allele,
            alternate,
        )
        .map_err(at)?;
        changes.push(FixedAllele {
            site: Site {
                seq,
                pos,
                reference: reference_allele.to_vec(),
                alternate: alternate.to_vec(),
                frequencies: Vec::new(),
            },
            carriers: vec![(column * ploidy + copy - 1) as u32],
            origin: Origin {
                source,
                line: index + 1,
            },
        });
    }
    Ok(changes)
}

/// El cambio de un sitio sin sus bases comunes ([`Site::edit`]).
type SiteEdit<'a> = (usize, usize, &'a [u8]);

/// Lo que dejó la reunión de lo fijado, para `scenario.json`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FixedReport {
    /// Locus fijados.
    pub loci: u64,
    /// Copias que llevaban algún cambio en un locus y quedaron iguales a la
    /// referencia en él (efecto neto nulo, caso límite 19).
    pub net_null_copies: u64,
}

/// Nombre de una copia para los mensajes: «copia 2 de «P1_3»».
fn copy_name(copy: u32, individuals: &[String], ploidy: usize) -> String {
    let copy = copy as usize;
    format!(
        "la copia {} de «{}»",
        copy % ploidy + 1,
        individuals[copy / ploidy]
    )
}

/// Si la posición del cambio de un sitio es **ambigua**: quitar primero el
/// prefijo común y quitar primero el sufijo común no dan la misma ventana
/// (`GCACA>GCACACA` puede ser una `CA` tras la `G` o al final). Un cambio
/// normalizado (SNP, *indel* alineado a la izquierda) nunca lo es.
fn is_ambiguous(site: &Site) -> bool {
    let (reference, alternate) = (&site.reference, &site.alternate);
    let suffix = reference
        .iter()
        .rev()
        .zip(alternate.iter().rev())
        .take_while(|(r, a)| r == a)
        .count();
    let prefix = reference[..reference.len() - suffix]
        .iter()
        .zip(&alternate[..alternate.len() - suffix])
        .take_while(|(r, a)| r == a)
        .count();
    let (start, end, _) = site.edit();
    (start, end) != (site.pos + prefix, site.end() - suffix)
}

/// **Hasta dónde se retiene la escritura de la verdad** (F1-SNV-07; casos
/// límite 105 y 115): por secuencia (`sequences` en total), la posición
/// (base 0) del último de los cambios suministrados por copia `alleles`
/// (formas 2 y 3) **que alteran la longitud** (`REF` y `ALT` de longitudes
/// distintas), si tiene alguno. Es lo que recibe
/// [`crate::vcf::TruthWriter::hold_unnormalized`]; lo usan el programa y las
/// búsquedas adversariales del escritor.
///
/// **Acotado en la versión 2** (enmienda de F1-SNV-07, decidida por el
/// responsable el 24/12/2026, entrega 19): solo un cambio que altera la
/// longitud se alinea a la izquierda de su posición, y los casos límite 105
/// y 115 necesitan uno; un cambio de igual longitud nunca empieza antes de
/// su posición. Con la regla anterior, todos los cambios contaban, y una
/// secuencia de fundadores (solo SNP) retenía todos sus registros hasta el
/// final. Retrasar menos no cambia ningún registro escrito.
#[must_use]
pub fn held_positions(alleles: &[FixedAllele], sequences: usize) -> Vec<Option<usize>> {
    let mut held: Vec<Option<usize>> = vec![None; sequences];
    for allele in alleles
        .iter()
        .filter(|allele| allele.site.reference.len() != allele.site.alternate.len())
    {
        let last = &mut held[allele.site.seq];
        *last = Some(last.map_or(allele.site.pos, |pos| pos.max(allele.site.pos)));
    }
    held
}

/// **Reúne lo fijado** (formas 2 y 3) en loci con el alelo de cada copia;
/// ver la cabecera del módulo. `sources` nombra los ficheros de los
/// orígenes, para los mensajes.
///
/// Dos cambios de una misma copia cuyos `REF` se solapan solo se admiten si
/// la posición de los dos no es ambigua ([`is_ambiguous`]) y sus cambios no
/// se pisan; si no, se rechazan (decidido por el responsable el 9/11/2026):
/// combinarlos dependería de una convención arbitraria y `bcftools
/// consensus` los rechaza. Valen así un SNP en el ancla de una inserción,
/// una inserción y una deleción que se anulan y una deleción anclada en una
/// base que otra deleción de la copia ya borró (las dos se funden).
pub fn build_fixed(
    alleles: Vec<FixedAllele>,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    sources: &[String],
) -> Result<(Matrix, FixedReport), String> {
    build_carried(alleles, reference, individuals, ploidy, sources, false)
}

/// **Lo fijado, reunido secuencia a secuencia** (V2-ESC-04): recibe los
/// alelos de lo fijado por copia en el orden en que se leen
/// ([`Self::push`]) y reúne los de cada secuencia en loci ([`build_fixed`])
/// en cuanto llega otra, de modo que solo guarda a la vez los alelos de una
/// secuencia; los loci reunidos ocupan un bit por copia y alelo
/// ([`FixedAlleles`]). El resultado ([`Self::finish`]) es el mismo que
/// reuniendo todo de una vez.
///
/// **Es la entrada de cualquier fuente de genotipos por copia**, no solo
/// del VCF de la forma 2 ([`read_genotype_vcf`]). Una fuente que no es un
/// VCF (los fundadores de la versión 2, que llegan por secuencia con la
/// posición, la base de referencia y los alternativos de cada sitio y el
/// índice del alelo de cada copia) hace lo mismo que el lector del VCF:
/// crea el reunidor con [`Self::new`], llama a [`Self::push`] con un
/// [`FixedAllele`] por cada alternativo que lleva alguna copia (el sitio
/// con `REF` y ese `ALT`, sus portadores en orden de copia del escenario,
/// individuo × ploidía + copia, y un [`Origin`] que nombre su fuente en
/// `sources` para los mensajes), una secuencia detrás de otra, y termina
/// con [`Self::finish`]. Puede mezclarse con lo de la forma 3 (`extra`).
pub struct FixedBuilder<'a> {
    reference: &'a Reference,
    individuals: &'a [String],
    ploidy: usize,
    sources: &'a [String],
    /// Los alelos que no llegan por [`Self::push`] (los de la forma 3), en
    /// orden de secuencia: se suman a los de cada secuencia al reunirla.
    extra: &'a [FixedAllele],
    /// Si cada secuencia se reúne en cuanto llega otra; si no, todas al
    /// final.
    grouped: bool,
    /// Si se guardan los sitios de todos los alelos (los necesita la
    /// clasificación de los microsatélites).
    keep_changes: bool,
    current: Option<usize>,
    /// Los alelos de cada secuencia aún sin reunir.
    pending: Vec<Vec<FixedAllele>>,
    done: Vec<bool>,
    parts: Vec<Option<Matrix>>,
    report: FixedReport,
    held: Vec<Option<usize>>,
    changes: Vec<Vec<Site>>,
    /// El error de reunir la secuencia de menor índice que ha fallado: es
    /// el que daría reunirlo todo de una vez.
    error: Option<(usize, String)>,
}

/// Lo fijado por copia ya reunido ([`FixedBuilder::finish`]).
pub struct LoadedFixed {
    pub matrix: Matrix,
    pub report: FixedReport,
    /// Por secuencia, la posición del último alelo que altera la longitud,
    /// si tiene alguno ([`held_positions`]).
    pub held: Vec<Option<usize>>,
    /// Los sitios de todos los alelos, en orden de secuencia y posición;
    /// vacío si no se pidieron.
    pub changes: Vec<Site>,
}

impl<'a> FixedBuilder<'a> {
    /// `extra` va en orden de secuencia. Con `grouped`, cada secuencia se
    /// reúne en cuanto llega otra y [`Self::push`] pide volver a empezar si
    /// una ya reunida vuelve a aparecer; sin él, todas se reúnen al final.
    #[must_use]
    pub fn new(
        reference: &'a Reference,
        individuals: &'a [String],
        ploidy: usize,
        sources: &'a [String],
        extra: &'a [FixedAllele],
        grouped: bool,
        keep_changes: bool,
    ) -> Self {
        debug_assert!(extra.is_sorted_by_key(|allele| allele.site.seq));
        let sequences = reference.sequences.len();
        Self {
            reference,
            individuals,
            ploidy,
            sources,
            extra,
            grouped,
            keep_changes,
            current: None,
            pending: vec![Vec::new(); sequences],
            done: vec![false; sequences],
            parts: vec![None; sequences],
            report: FixedReport::default(),
            held: vec![None; sequences],
            changes: vec![Vec::new(); sequences],
            error: None,
        }
    }

    /// Añade un alelo. Si es de otra secuencia que el anterior, reúne
    /// antes la anterior; si su secuencia ya está reunida (la fuente no
    /// viene agrupada por secuencia), pide volver a empezar
    /// ([`Flow::Restart`]) con un reunidor sin `grouped`.
    pub fn push(&mut self, allele: FixedAllele) -> Flow {
        let seq = allele.site.seq;
        if self.grouped && self.current != Some(seq) {
            if let Some(previous) = self.current {
                self.close(previous);
            }
            if self.done[seq] {
                return Flow::Restart;
            }
            self.current = Some(seq);
        }
        self.pending[seq].push(allele);
        Flow::Continue
    }

    /// Reúne la secuencia `seq` con sus alelos y los de `extra`.
    fn close(&mut self, seq: usize) {
        self.done[seq] = true;
        let mut alleles = std::mem::take(&mut self.pending[seq]);
        let first = self.extra.partition_point(|allele| allele.site.seq < seq);
        alleles.extend(
            self.extra[first..]
                .iter()
                .take_while(|allele| allele.site.seq == seq)
                .cloned(),
        );
        if alleles.is_empty() {
            return;
        }
        self.held[seq] = held_positions(&alleles, self.reference.sequences.len())[seq];
        if self.keep_changes {
            let changes = &mut self.changes[seq];
            changes.extend(alleles.iter().map(|allele| allele.site.clone()));
            changes.sort_unstable_by_key(|site| site.pos);
        }
        match build_fixed(
            alleles,
            self.reference,
            self.individuals,
            self.ploidy,
            self.sources,
        ) {
            Ok((matrix, report)) => {
                self.parts[seq] = Some(matrix);
                self.report.loci += report.loci;
                self.report.net_null_copies += report.net_null_copies;
            }
            Err(e) => {
                if self.error.as_ref().is_none_or(|(other, _)| seq < *other) {
                    self.error = Some((seq, e));
                }
            }
        }
    }

    /// Reúne lo que falta y junta las secuencias en orden, o devuelve el
    /// error de la primera secuencia que no se pudo reunir.
    pub fn finish(mut self) -> Result<LoadedFixed, String> {
        for seq in 0..self.done.len() {
            if !self.done[seq] {
                self.close(seq);
            }
        }
        if let Some((_, e)) = self.error {
            return Err(e);
        }
        let mut matrix = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        for part in self.parts.into_iter().flatten() {
            let offset = matrix.sites.len();
            matrix.loci.extend(part.loci.into_iter().map(|locus| Locus {
                first: locus.first + offset,
                last: locus.last + offset,
                draw: locus.draw,
            }));
            matrix.sites.extend(part.sites);
        }
        Ok(LoadedFixed {
            matrix,
            report: self.report,
            held: self.held,
            changes: self.changes.into_iter().flatten().collect(),
        })
    }
}

/// **Reúne las variantes privadas** (F1-PRIV-02) en loci de portadores
/// ([`Draw::Owned`]), con las mismas reglas que [`build_fixed`]: las de
/// copias distintas que comparten bases forman un locus, y una copia lleva en
/// él el tramo con todas las suyas aplicadas. Dos privadas de una misma copia
/// nunca comparten bases (se colocan así), de modo que los rechazos de
/// [`build_fixed`] por cambios de una copia que se pisan no pueden darse; sí
/// el de más de 255 alelos alternativos en un locus (caso límite 73).
pub(crate) fn build_owned(
    alleles: Vec<FixedAllele>,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
) -> Result<(Matrix, FixedReport), String> {
    let sources = ["variantes privadas".to_owned()];
    build_carried(alleles, reference, individuals, ploidy, &sources, true)
}

/// [`build_fixed`] y [`build_owned`]: con `owned`, cada locus guarda solo
/// sus portadores; si no, el alelo de cada copia del escenario, empaquetado.
fn build_carried(
    mut alleles: Vec<FixedAllele>,
    reference: &Reference,
    individuals: &[String],
    ploidy: usize,
    sources: &[String],
    owned: bool,
) -> Result<(Matrix, FixedReport), String> {
    let copies = individuals.len() * ploidy;
    alleles.sort_by(|left, right| {
        let (l, r) = (&left.site, &right.site);
        (
            l.seq,
            l.pos,
            &l.reference,
            &l.alternate,
            left.origin.source,
            left.origin.line,
        )
            .cmp(&(
                r.seq,
                r.pos,
                &r.reference,
                &r.alternate,
                right.origin.source,
                right.origin.line,
            ))
    });
    // Una fuente sin líneas (los fundadores, V2-MUT-06) se nombra sin ella:
    // su origen es la secuencia y la posición, que ya van delante.
    let describe = |allele: &FixedAllele| {
        let site = &allele.site;
        let line = match allele.origin.line {
            0 => String::new(),
            line => format!(", línea {line}"),
        };
        format!(
            "{}:{} {}>{} («{}»{line})",
            reference.sequences[site.seq].id,
            site.pos + 1,
            String::from_utf8_lossy(&site.reference),
            String::from_utf8_lossy(&site.alternate),
            sources[allele.origin.source],
        )
    };
    let mut report = FixedReport::default();
    let mut sites = Vec::new();
    let mut loci = Vec::new();
    let mut start = 0;
    while start < alleles.len() {
        let seq = alleles[start].site.seq;
        let span_start = alleles[start].site.pos;
        let mut span_end = alleles[start].site.end();
        let mut stop = start + 1;
        while stop < alleles.len()
            && alleles[stop].site.seq == seq
            && alleles[stop].site.pos < span_end
        {
            span_end = span_end.max(alleles[stop].site.end());
            stop += 1;
        }
        let cluster = &alleles[start..stop];
        start = stop;
        let bases = &reference.sequences[seq].bases;
        let reference_span = &bases[span_start..span_end];
        let mut carried: Vec<(u32, usize)> = cluster
            .iter()
            .enumerate()
            .flat_map(|(index, allele)| allele.carriers.iter().map(move |copy| (*copy, index)))
            .collect();
        carried.sort_unstable();
        let mut per_copy: Vec<(u32, Vec<u8>)> = Vec::new();
        let mut index = 0;
        let mut changes: Vec<&FixedAllele> = Vec::new();
        while index < carried.len() {
            let copy = carried[index].0;
            changes.clear();
            while index < carried.len() && carried[index].0 == copy {
                changes.push(&cluster[carried[index].1]);
                index += 1;
            }
            // Los cambios de la copia van en orden de posición: se comparan
            // los que solapan su `REF`.
            for (k, first) in changes.iter().enumerate() {
                for second in &changes[k + 1..] {
                    if second.site.pos >= first.site.end() {
                        break;
                    }
                    let same = (&first.site.reference, &first.site.alternate)
                        == (&second.site.reference, &second.site.alternate)
                        && first.site.pos == second.site.pos;
                    let problem = if same {
                        Some("lleva dos veces el cambio")
                    } else if is_ambiguous(&first.site) || is_ambiguous(&second.site) {
                        Some(
                            "lleva dos cambios cuyos REF se solapan y la posición de alguno es \
                             ambigua (puede ir al principio o al final de su REF)",
                        )
                    } else {
                        None
                    };
                    if let Some(problem) = problem {
                        return Err(format!(
                            "{} {problem}: {} y {}",
                            copy_name(copy, individuals, ploidy),
                            describe(first),
                            describe(second)
                        ));
                    }
                }
            }
            let mut edits: Vec<(SiteEdit<'_>, &FixedAllele)> = changes
                .iter()
                .map(|allele| (allele.site.edit(), *allele))
                .collect();
            edits.sort_by_key(|((start, end, _), _)| (*start, *end));
            for pair in edits.windows(2) {
                let ((start, end, _), first) = pair[0];
                let ((next_start, next_end, _), second) = pair[1];
                let both_insertions = start == end && next_start == next_end;
                if next_start < end || (both_insertions && start == next_start) {
                    return Err(format!(
                        "{} lleva dos cambios que se pisan: {} y {}",
                        copy_name(copy, individuals, ploidy),
                        describe(first),
                        describe(second)
                    ));
                }
            }
            let mut allele = Vec::with_capacity(reference_span.len() + 8);
            let mut cursor = span_start;
            for ((start, end, new), _) in &edits {
                allele.extend_from_slice(&bases[cursor..*start]);
                allele.extend_from_slice(new);
                cursor = *end;
            }
            allele.extend_from_slice(&bases[cursor..span_end]);
            if allele == reference_span {
                report.net_null_copies += 1;
            } else {
                per_copy.push((copy, allele));
            }
        }
        if per_copy.is_empty() {
            continue;
        }
        let mut distinct: Vec<&Vec<u8>> = per_copy.iter().map(|(_, allele)| allele).collect();
        distinct.sort_unstable();
        distinct.dedup();
        if distinct.len() > LOCUS_ALTERNATE_LIMIT {
            let (what, advice) = if owned {
                (
                    "el locus de variantes privadas",
                    "; baje la media o la densidad de [private]",
                )
            } else {
                ("el locus suministrado", "")
            };
            return Err(format!(
                "{what} {}:{}-{span_end} tiene {} alelos alternativos distintos \
                 (máximo {LOCUS_ALTERNATE_LIMIT}){advice}",
                reference.sequences[seq].id,
                span_start + 1,
                distinct.len()
            ));
        }
        let first = sites.len();
        let index_of: BTreeMap<&Vec<u8>, u8> = distinct
            .iter()
            .enumerate()
            .map(|(index, allele)| (*allele, index as u8 + 1))
            .collect();
        let draw = if owned {
            Draw::Owned(
                per_copy
                    .iter()
                    .map(|(copy, allele)| (*copy, index_of[allele]))
                    .collect(),
            )
        } else {
            let carriers: Vec<(u32, u8)> = per_copy
                .iter()
                .map(|(copy, allele)| (*copy, index_of[allele]))
                .collect();
            Draw::Fixed(FixedAlleles::from_carriers(copies, &carriers))
        };
        for allele in &distinct {
            sites.push(Site {
                seq,
                pos: span_start,
                reference: reference_span.to_vec(),
                alternate: (*allele).clone(),
                frequencies: Vec::new(),
            });
        }
        loci.push(Locus {
            first,
            last: sites.len(),
            draw,
        });
        report.loci += 1;
    }
    Ok((
        Matrix {
            sites,
            loci,
            dropped_all_zero: 0,
        },
        report,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::individual::apply_sites;
    use crate::matrix::tests::reference_of;

    /// 25 `A`, 26 `T`, 27 `G` (base 1); tira de `T` en 9..13 tras la `G` 8.
    const BASES: &[u8] = b"GACGTACGTTTTTGCAGTCAAGGCATGCATCGACCATGCA";
    const HEADER: &str = "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";

    /// Posición base 1, `REF`, `ALT` y frecuencias o portadores.
    type Row<'a, T> = (usize, &'a [u8], &'a [u8], &'a [T]);

    fn names(ids: &[&str]) -> Vec<String> {
        ids.iter().map(|id| (*id).to_owned()).collect()
    }

    fn frequency_vcf(records: &str) -> Result<Vec<Site>, String> {
        parse_frequency_vcf(
            &format!("{HEADER}\n{records}"),
            &reference_of(BASES),
            &names(&["P1", "P2"]),
        )
    }

    /// Forma 1 bis: `INFO/AF` vale para las poblaciones sin `AF_<id>`; cada
    /// `ALT` de un registro multialélico se recorta a su sitio (`3 CGT>CAT`
    /// es el SNP `4 G>A`). Muere si `AF_<id>` no manda o si no se recorta
    /// (el par sin recortar no es un SNP ni un *indel* anclado).
    #[test]
    fn a_frequency_vcf_gives_one_site_per_alt_with_af_by_population() {
        let sites = frequency_vcf(
            "chr1\t3\t.\tCGT\tC,CAT\t.\t.\tAF=0.1,0.2;AF_P2=0.3,0.4\n\
             chr1\t14\t.\tg\ta\t.\tPASS\tDP=3;AF=0.5\tGT\t0|1\n",
        )
        .unwrap();
        let got: Vec<Row<'_, f64>> = sites
            .iter()
            .map(|s| {
                (
                    s.pos + 1,
                    s.reference.as_slice(),
                    s.alternate.as_slice(),
                    s.frequencies.as_slice(),
                )
            })
            .collect();
        assert_eq!(
            got,
            [
                (3, &b"CGT"[..], &b"C"[..], &[0.1, 0.3][..]),
                (4, b"G", b"A", &[0.2, 0.4]),
                (14, b"G", b"A", &[0.5, 0.5]),
            ]
        );
    }

    /// Forma 1 bis: el par se recorta quitando **primero el sufijo** común,
    /// como `bcftools norm`: `25 AT>ATT` es la inserción normalizada
    /// `25 A>AT` (quitando primero el prefijo saldría `26 T>TT`, sin
    /// normalizar, y se rechazaría).
    #[test]
    fn a_frequency_vcf_trims_the_suffix_first() {
        let sites = frequency_vcf("chr1\t25\t.\tAT\tATT,A\t.\t.\tAF=0.1,0.2\n").unwrap();
        let got: Vec<(usize, &[u8], &[u8])> = sites
            .iter()
            .map(|s| (s.pos + 1, s.reference.as_slice(), s.alternate.as_slice()))
            .collect();
        assert_eq!(got, [(25, &b"A"[..], &b"AT"[..]), (25, b"AT", b"A")]);
    }

    /// Forma 1 bis, rechazos con mensaje claro: VCF mal formado, contig
    /// desconocido, `REF` distinta de la referencia, sin normalizar (con su
    /// forma normal), frecuencias ausentes o mal contadas, alelos simbólicos
    /// y un *indel* de 50 pb.
    #[test]
    fn a_frequency_vcf_is_rejected_with_a_clear_message() {
        let fifty = format!("C{}", "A".repeat(50));
        let cases = [
            (
                "chr1\t3\t.\tC\tA\t.\t.\tAF=0.1\n".to_owned(),
                "",
                "cabecera",
            ),
            (
                "chr1\t3\t.\tC\tA\t.\t.\n".to_owned(),
                HEADER,
                "al menos 8 columnas",
            ),
            (
                "chr1\tx\t.\tC\tA\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "posición «x»",
            ),
            (
                "chr9\t3\t.\tC\tA\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "«chr9» no está en la referencia",
            ),
            (
                "chr1\t3\t.\tG\tA\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "REF «G» no coincide con la referencia en chr1:3 («C»)",
            ),
            (
                "chr1\t10\t.\tTT\tT\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "su forma normal es chr1:8 GT>G",
            ),
            (
                "chr1\t3\t.\tC\tA\t.\t.\t.\n".to_owned(),
                HEADER,
                "falta INFO/AF (o INFO/AF_P1)",
            ),
            (
                "chr1\t3\t.\tC\tA,T\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "uno por ALT",
            ),
            (
                "chr1\t3\t.\tC\tA\t.\t.\tAF=1.5\n".to_owned(),
                HEADER,
                "«1.5» debe estar en [0, 1]",
            ),
            (
                "chr1\t3\t.\tC\tA\t.\t.\tAF=0.1\nchr1\t3\t.\tCGT\tAGT\t.\t.\tAF=0.2\n".to_owned(),
                HEADER,
                "línea 4 del VCF: el sitio del ALT 1 ya estaba en otro registro",
            ),
            (
                "chr1\t3\t.\tC\t<DEL>\t.\t.\tAF=0.1\n".to_owned(),
                HEADER,
                "no admitido",
            ),
            (
                format!("chr1\t3\t.\tC\t{fifty}\t.\t.\tAF=0.1\n"),
                HEADER,
                "desde 50 es estructural",
            ),
        ];
        for (records, header, expected) in cases {
            let error = parse_frequency_vcf(
                &format!("{header}\n{records}"),
                &reference_of(BASES),
                &names(&["P1", "P2"]),
            )
            .unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
    }

    fn genotype_vcf(samples: &str, records: &str) -> Result<Vec<FixedAllele>, String> {
        parse_genotype_vcf(
            &format!("{HEADER}\tFORMAT\t{samples}\n{records}"),
            &reference_of(BASES),
            &names(&["A", "B"]),
            2,
            0,
        )
        .map(|(alleles, _)| alleles)
    }

    /// Forma 2: las columnas se emparejan con los individuos por su nombre
    /// (el VCF los trae en otro orden), cada copia toma el `ALT` de su `GT`
    /// tal cual (un registro sin normalizar, `10 TT>T`, vale), un homocigoto
    /// sin fase vale y un `ALT` `.` no aporta nada. La muestra `Z`, que no es
    /// un individuo del escenario, se ignora y se anota (D1 del responsable,
    /// 9/11/2026); lleva alelos alternativos en todos los registros, así que
    /// si se colara aparecería entre los portadores. Muere si las columnas se
    /// toman en el orden del VCF, si se cambia la fase o si `Z` se rechaza o
    /// se cuela.
    #[test]
    fn a_genotype_vcf_gives_each_copy_its_phased_allele() {
        let (alleles, report) = parse_genotype_vcf(
            &format!(
                "{HEADER}\tFORMAT\tB\tZ\tA\n\
                 chr1\t3\t.\tCGT\tC,CAT\t.\t.\t.\tGT:DP\t0|2:7\t1|2:1\t1|0:3\n\
                 chr1\t10\t.\tTT\tT\t.\t.\t.\tGT\t1|1\t1|1\t0|0\n\
                 chr1\t14\t.\tG\tA\t.\t.\t.\tGT\t1/1\t1|1\t0/0\n\
                 chr1\t20\t.\tA\t.\t.\t.\t.\tGT\t0|0\t0|0\t0|0\n"
            ),
            &reference_of(BASES),
            &names(&["A", "B"]),
            2,
            0,
        )
        .unwrap();
        assert_eq!(
            report,
            GenotypeReport {
                records: 4,
                alleles: 4,
                ignored_samples: vec!["Z".to_owned()],
            }
        );
        let got: Vec<Row<'_, u32>> = alleles
            .iter()
            .map(|a| {
                (
                    a.site.pos + 1,
                    a.site.reference.as_slice(),
                    a.site.alternate.as_slice(),
                    a.carriers.as_slice(),
                )
            })
            .collect();
        // A es la columna 0 (copias 0 y 1) y B la 1 (copias 2 y 3).
        assert_eq!(
            got,
            [
                (3, &b"CGT"[..], &b"C"[..], &[0][..]),
                (3, b"CGT", b"CAT", &[3]),
                (10, b"TT", b"T", &[2, 3]),
                (14, b"G", b"A", &[2, 3]),
            ]
        );
    }

    /// Forma 2, rechazos con mensaje claro.
    #[test]
    fn a_genotype_vcf_is_rejected_with_a_clear_message() {
        let record =
            |gt_a: &str, gt_b: &str| format!("chr1\t3\t.\tC\tA,T\t.\t.\t.\tGT\t{gt_a}\t{gt_b}\n");
        let cases = [
            ("A\tB", record("0/1", "0|0"), "no está faseado"),
            ("A\tB", record(".|0", "0|0"), "alelo ausente"),
            (
                "A\tB",
                record("1", "0|0"),
                "lleva 1 alelos y la ploidía del escenario es 2",
            ),
            (
                "A\tB",
                record("3|0", "0|0"),
                "«3» no es 0 ni el número de un ALT",
            ),
            (
                "A",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\n".to_owned(),
                "faltan en el VCF los individuos de la configuración [B]",
            ),
            (
                "C\tA",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "faltan en el VCF los individuos de la configuración [B]",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\nchr1\t4\t.\tG\tA\t.\t.\t.\tGT\t0|1\t0|0\n#CHROM\n"
                    .to_owned(),
                "línea de cabecera después de los registros",
            ),
            (
                "A\tA",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "«A» está repetida",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tDP\t3\t4\n".to_owned(),
                "FORMAT no lleva GT",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\n".to_owned(),
                "se esperan 11 columnas",
            ),
            (
                "A\tB",
                "chrX\t3\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "«chrX» no está en la referencia",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tCT\tC\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "REF «CT» no coincide",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tC\t*\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "no admitido",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tN\tA\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "una N no puede",
            ),
            // Menor m5 de la revisión de la versión 0.5.0: un `ALT` igual a
            // `REF` se rechaza, como en el TSV de sitios y el de cambios
            // (antes entraba y contaba como copia nula).
            (
                "A\tB",
                "chr1\t3\t.\tC\tC\t.\t.\t.\tGT\t0|1\t0|0\n".to_owned(),
                "ALT «C» es igual a REF",
            ),
            (
                "A\tB",
                "chr1\t3\t.\tCG\tC,cg\t.\t.\t.\tGT\t0|2\t0|0\n".to_owned(),
                "ALT «cg» es igual a REF",
            ),
        ];
        for (samples, records, expected) in cases {
            let error = genotype_vcf(samples, &records).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
        let error =
            parse_genotype_vcf("##x\n", &reference_of(BASES), &names(&["A"]), 2, 0).unwrap_err();
        assert!(error.contains("falta la cabecera"), "{error}");
    }

    /// **Caso límite 13 con la decisión del 15/11/2026** (hallazgo M1 de la
    /// revisión de la versión 0.5.0): en la forma 2, una N en la primera
    /// base de `REF` se admite si coincide con la referencia y todos los
    /// `ALT` la conservan, porque solo hace de ancla común (es lo que escribe
    /// la verdad al alinear un *indel* hasta una N). Una N que algún `ALT`
    /// cambia (un SNP, `NA>CA`, o la deleción de la propia N, `NA>A`), una N
    /// que no es la primera base y una N sin `ALT` se rechazan; el VCF de
    /// frecuencias, que exige filas normalizadas, sigue sin admitir ninguna.
    /// La de ida y vuelta es `tests/supplied.rs::a_truth_anchored_on_an_n_is_read_back_as_genotypes`.
    #[test]
    fn a_genotype_vcf_admits_an_n_only_as_the_shared_anchor() {
        const WITH_N: &[u8] = b"GNAATCGTACGTNNACACAC";
        let read = |records: &str| {
            parse_genotype_vcf(
                &format!("{HEADER}\tFORMAT\tA\tB\n{records}"),
                &reference_of(WITH_N),
                &names(&["A", "B"]),
                2,
                0,
            )
            .map(|(alleles, _)| alleles)
        };
        let alleles = read(
            "chr1\t2\t.\tNA\tN,NAA\t.\t.\t.\tGT\t1|0\t2|0\n\
             chr1\t14\t.\tn\tnA\t.\t.\t.\tGT\t0|1\t0|0\n",
        )
        .unwrap();
        let got: Vec<Row<'_, u32>> = alleles
            .iter()
            .map(|a| {
                (
                    a.site.pos + 1,
                    a.site.reference.as_slice(),
                    a.site.alternate.as_slice(),
                    a.carriers.as_slice(),
                )
            })
            .collect();
        assert_eq!(
            got,
            [
                (2, &b"NA"[..], &b"N"[..], &[0][..]),
                (2, b"NA", b"NAA", &[2]),
                (14, b"N", b"NA", &[1]),
            ]
        );
        for (record, expected) in [
            ("chr1\t2\t.\tN\tA", "ALT «A» cambia la N de REF «N»"),
            ("chr1\t2\t.\tNA\tCA", "ALT «CA» cambia la N"),
            ("chr1\t2\t.\tNA\tA", "ALT «A» cambia la N"),
            ("chr1\t2\t.\tNA\tN,A", "ALT «A» cambia la N"),
            ("chr1\t1\t.\tGN\tG", "REF «GN» debe ser A, C, G o T"),
            ("chr1\t2\t.\tNA\tNN", "ALT «NN» no admitido"),
            ("chr1\t2\t.\tN\t.", "REF «N» sin ALT"),
            ("chr1\t3\t.\tNA\tN", "REF «NA» no coincide"),
        ] {
            let error = read(&format!("{record}\t.\t.\t.\tGT\t1|0\t0|0\n")).unwrap_err();
            assert!(error.contains(expected), "{record}: {error}");
            assert!(error.contains("línea 3 del VCF"), "{record}: {error}");
        }
        let error = parse_frequency_vcf(
            &format!("{HEADER}\nchr1\t2\t.\tNA\tN\t.\t.\tAF=0.1\n"),
            &reference_of(WITH_N),
            &names(&["P1"]),
        )
        .unwrap_err();
        assert!(
            error.contains("REF «NA» debe ser A, C, G o T (una N no puede ser ancla ni SNP)"),
            "{error}"
        );
    }

    /// **Caso límite 128** en el VCF de frecuencias y en los cambios por
    /// copia (hallazgo M2 de la revisión de la versión 0.5.0): sobre
    /// `AAAACG…`, `1 AA>A` y `1 A>AA` están normalizados y se aceptan; `3
    /// AA>A` se rechaza mostrando su forma normal, `1 AA>A`. La del TSV de
    /// sitios es `matrix::tests::an_indel_aligned_to_the_first_base_of_a_sequence_is_normalized`.
    #[test]
    fn indels_at_the_first_base_are_normalized_in_the_frequency_vcf_and_the_changes() {
        const RUN_FIRST: &[u8] = b"AAAACGTTTTGCAGCAG";
        let frequencies = |records: &str| {
            parse_frequency_vcf(
                &format!("{HEADER}\n{records}"),
                &reference_of(RUN_FIRST),
                &names(&["P1"]),
            )
        };
        let sites = frequencies("chr1\t1\t.\tAA\tA,AAA\t.\t.\tAF=0.1,0.2\n").unwrap();
        assert_eq!(sites.len(), 2);
        let error = frequencies("chr1\t3\t.\tAA\tA\t.\t.\tAF=0.1\n").unwrap_err();
        assert!(error.contains("su forma normal es chr1:1 AA>A"), "{error}");
        let accepted = changes("A\t1\tchr1\t1\tAA\tA\nB\t2\tchr1\t1\tA\tAA\n", RUN_FIRST).unwrap();
        assert_eq!(accepted.len(), 2);
        for (row, normal) in [
            ("A\t1\tchr1\t3\tAA\tA\n", "su forma normal es chr1:1 AA>A"),
            ("A\t1\tchr1\t4\tA\tAA\n", "su forma normal es chr1:1 A>AA"),
        ] {
            let error = changes(row, RUN_FIRST).unwrap_err();
            assert!(error.contains(normal), "{error}");
        }
    }

    fn changes(rows: &str, bases: &[u8]) -> Result<Vec<FixedAllele>, String> {
        parse_changes(
            &format!("{CHANGES_HEADER}\n{rows}"),
            &reference_of(bases),
            &names(&["A", "B"]),
            2,
            0,
        )
    }

    /// Una secuencia al azar donde las deleciones de 49 y de 50 pb ancladas
    /// en la 2 (`C`) están normalizadas (la base 51 es `G`, la 52 `T`).
    const LONG: &[u8] = b"GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATT";

    /// **Caso límite 11**: un cambio escrito a mano de 50 pb ya no es un
    /// *indel* pequeño (el programa viejo dejaba pasar una inserción de 60 y
    /// una deleción de 80); 49 sí lo es, en inserción y en deleción. Muere si
    /// los cambios no pasan por la frontera.
    #[test]
    fn hand_written_changes_stop_at_the_small_indel_boundary() {
        let insertion = |length: usize| format!("A\t1\tchr1\t2\tC\tC{}\n", "A".repeat(length));
        let deletion = |length: usize| {
            format!(
                "B\t2\tchr1\t2\t{}\tC\n",
                String::from_utf8_lossy(&LONG[1..=1 + length])
            )
        };
        let accepted = changes(&format!("{}{}", insertion(49), deletion(49)), LONG).unwrap();
        assert_eq!(accepted.len(), 2);
        assert_eq!(accepted[1].carriers, [3]);
        for row in [insertion(50), deletion(50), insertion(60), deletion(80)] {
            let error = changes(&row, LONG).unwrap_err();
            assert!(error.contains("desde 50 es estructural"), "{row}: {error}");
        }
    }

    /// Forma 3, rechazos con mensaje claro: cabecera, individuo o copia que
    /// no existen, contig desconocido, `REF` distinta y cambio sin
    /// normalizar, con su forma normal.
    #[test]
    fn hand_written_changes_are_rejected_with_a_clear_message() {
        let cases = [
            ("Z\t1\tchr1\t3\tC\tA\n", "«Z» no está en la configuración"),
            ("A\t3\tchr1\t3\tC\tA\n", "copy «3» debe estar entre 1 y 2"),
            ("A\t0\tchr1\t3\tC\tA\n", "copy «0»"),
            ("A\t1\tchr2\t3\tC\tA\n", "«chr2» no está en la referencia"),
            (
                "A\t1\tchr1\t3\tG\tA\n",
                "no coincide con la referencia en chr1:3",
            ),
            ("A\t1\tchr1\t10\tTT\tT\n", "su forma normal es chr1:8 GT>G"),
            ("A\t1\tchr1\t3\tC\n", "6 columnas"),
        ];
        for (row, expected) in cases {
            let error = changes(row, BASES).unwrap_err();
            assert!(error.contains(expected), "{expected}: {error}");
        }
        let error = parse_changes(
            "individual\tcopy\n",
            &reference_of(BASES),
            &names(&["A"]),
            2,
            0,
        )
        .unwrap_err();
        assert!(error.contains("primera línea"), "{error}");
    }

    fn fixed(rows: &str) -> Result<(Matrix, FixedReport), String> {
        build_fixed(
            changes(rows, BASES)?,
            &reference_of(BASES),
            &names(&["A", "B"]),
            2,
            &names(&["c.tsv"]),
        )
    }

    fn row(matrix: &Matrix, locus: usize) -> Vec<u8> {
        let Draw::Fixed(row) = &matrix.loci[locus].draw else {
            panic!("fixed");
        };
        row.to_vec()
    }

    /// **Caso límite 19**: una inserción y una deleción de la misma copia que
    /// se anulan (`25 A>ATG` y `25 ATG>A`) dejan la copia igual a la
    /// referencia: no lleva alelo alternativo. Otra copia con solo la
    /// inserción sí. Muere si la copia que se anula sale con un alelo
    /// (igual a la referencia) en vez de 0.
    #[test]
    fn cancelling_changes_leave_the_copy_as_the_reference() {
        let (matrix, report) = fixed(
            "A\t1\tchr1\t25\tA\tATG\n\
             A\t1\tchr1\t25\tATG\tA\n\
             B\t1\tchr1\t25\tA\tATG\n",
        )
        .unwrap();
        assert_eq!(report.net_null_copies, 1);
        assert_eq!(matrix.loci.len(), 1);
        assert_eq!(matrix.sites.len(), 1);
        assert_eq!(matrix.sites[0].reference, b"ATG");
        assert_eq!(matrix.sites[0].alternate, b"ATGTG");
        assert_eq!(row(&matrix, 0), [0, 0, 1, 0]);
    }

    /// Los cambios de una copia que comparten bases forman un solo alelo
    /// (SNP en el ancla de su inserción: `CTG`); los de copias distintas que
    /// se pisan, un locus con un alelo por copia; y dos cambios de una copia
    /// que se pisan, o el mismo dos veces, se rechazan.
    #[test]
    fn touching_changes_of_one_copy_make_one_allele_and_overlapping_ones_are_rejected() {
        let (matrix, _) = fixed(
            "A\t1\tchr1\t25\tA\tC\n\
             A\t1\tchr1\t25\tA\tATG\n",
        )
        .unwrap();
        assert_eq!(matrix.sites.len(), 1);
        assert_eq!(matrix.sites[0].alternate, b"CTG");
        let mut carried = vec![&matrix.sites[0]];
        let mut expected = BASES.to_vec();
        expected.splice(24..25, b"CTG".iter().copied());
        assert_eq!(apply_sites(BASES, &mut carried).unwrap(), expected);

        let (matrix, _) = fixed(
            "A\t1\tchr1\t25\tATG\tA\n\
             A\t2\tchr1\t26\tT\tC\n",
        )
        .unwrap();
        assert_eq!(matrix.loci.len(), 1);
        let alternates: Vec<&[u8]> = matrix
            .sites
            .iter()
            .map(|s| s.alternate.as_slice())
            .collect();
        assert_eq!(alternates, [&b"A"[..], b"ACG"]);
        assert_eq!(row(&matrix, 0), [1, 2, 0, 0]);

        for (rows, expected) in [
            (
                "A\t1\tchr1\t26\tT\tA\nA\t1\tchr1\t26\tT\tC\n",
                "la copia 1 de «A» lleva dos cambios que se pisan: chr1:26 T>A («c.tsv», línea 2) \
                 y chr1:26 T>C («c.tsv», línea 3)",
            ),
            ("A\t1\tchr1\t25\tA\tAC\nA\t1\tchr1\t25\tA\tAG\n", "se pisan"),
            ("A\t1\tchr1\t25\tATG\tA\nA\t1\tchr1\t26\tT\tC\n", "se pisan"),
            (
                "B\t2\tchr1\t26\tT\tC\nB\t2\tchr1\t26\tT\tC\n",
                "la copia 2 de «B» lleva dos veces el cambio: chr1:26 T>C («c.tsv», línea 2) y \
                 chr1:26 T>C («c.tsv», línea 3)",
            ),
        ] {
            let error = fixed(rows).unwrap_err();
            assert!(error.contains(expected), "{rows}: {error}");
        }
    }

    /// En la forma 3, una deleción anclada en una base que otra deleción de
    /// la misma copia ya borró (`25 ATG>A` y `27 GC>G`) se funde con ella: la
    /// copia pierde las bases 26 a 28. Sus `REF` se solapan, pero las dos
    /// están normalizadas y su posición no es ambigua (D2 del responsable).
    #[test]
    fn a_deletion_anchored_on_a_base_already_deleted_fuses_with_it() {
        let (matrix, _) = fixed(
            "A\t1\tchr1\t25\tATG\tA\n\
             A\t1\tchr1\t27\tGC\tG\n",
        )
        .unwrap();
        assert_eq!(matrix.sites.len(), 1);
        assert_eq!(
            (
                matrix.sites[0].pos + 1,
                &matrix.sites[0].reference[..],
                &matrix.sites[0].alternate[..]
            ),
            (25, &b"ATGC"[..], &b"A"[..])
        );
    }

    /// **D2 del responsable (hallazgo M1 de la revisión)**: dos cambios de
    /// una copia cuyos `REF` se solapan, si la posición de alguno es ambigua,
    /// se rechazan. `4 G(CA)×10>G(CA)×11` puede poner la `CA` nueva tras la
    /// `G` o al final del tracto; con el SNP `9 C>A` de la misma copia dentro
    /// de su `REF`, el haplotipo dependería de esa elección (antes se
    /// combinaban con una convención arbitraria y daban otro haplotipo que
    /// `4 G>GCA` más el SNP; `bcftools consensus` dice que se solapan). La
    /// inserción normalizada `4 G>GCA` con el mismo SNP sí vale, y el
    /// registro ambiguo solo, también. Muere si no se mira la ambigüedad.
    #[test]
    fn an_ambiguous_change_overlapping_another_of_the_same_copy_is_rejected() {
        let mut bases = b"AAAG".to_vec();
        bases.extend_from_slice(&b"CA".repeat(10));
        bases.extend_from_slice(b"TTGCA");
        let tract = "CA".repeat(10);
        let longer = "CA".repeat(11);
        let read = |records: &str| {
            let (alleles, _) = parse_genotype_vcf(
                &format!("{HEADER}\tFORMAT\tA\tB\n{records}"),
                &reference_of(&bases),
                &names(&["A", "B"]),
                2,
                0,
            )
            .unwrap();
            build_fixed(
                alleles,
                &reference_of(&bases),
                &names(&["A", "B"]),
                2,
                &names(&["g.vcf"]),
            )
        };
        let snp = "chr1\t9\t.\tC\tA\t.\t.\t.\tGT\t1|0\t0|0\n";
        let error = read(&format!(
            "chr1\t4\t.\tG{tract}\tG{longer}\t.\t.\t.\tGT\t1|0\t0|0\n{snp}"
        ))
        .unwrap_err();
        assert!(
            error.contains(&format!(
                "la copia 1 de «A» lleva dos cambios cuyos REF se solapan y la posición de \
                 alguno es ambigua (puede ir al principio o al final de su REF): chr1:4 \
                 G{tract}>G{longer} («g.vcf», línea 3) y chr1:9 C>A («g.vcf», línea 4)"
            )),
            "{error}"
        );
        assert!(read(&format!("chr1\t4\t.\tG\tGCA\t.\t.\t.\tGT\t1|0\t0|0\n{snp}")).is_ok());
        let alone = read(&format!(
            "chr1\t4\t.\tG{tract}\tG{longer}\t.\t.\t.\tGT\t1|0\t0|0\n\
             chr1\t9\t.\tC\tA\t.\t.\t.\tGT\t0|1\t0|0\n"
        ));
        assert!(alone.is_ok());
        // El ambiguo puede ser el segundo: el MNP `2 AAG>TTC`, de posición
        // única, pisa la `G` de la inserción ambigua. Muere si solo se mira
        // la ambigüedad del primero (verificado por la raíz).
        let error = read(&format!(
            "chr1\t2\t.\tAAG\tTTC\t.\t.\t.\tGT\t1|0\t0|0\n\
             chr1\t4\t.\tG{tract}\tG{longer}\t.\t.\t.\tGT\t1|0\t0|0\n"
        ))
        .unwrap_err();
        assert!(
            error.contains("la posición de alguno es ambigua"),
            "{error}"
        );
    }

    /// Caso límite 9 con lo suministrado: un locus con más de 255 alelos
    /// alternativos distintos se rechaza; con 255, no. 128 diploides llevan
    /// cada uno dos inserciones distintas en la misma ancla.
    #[test]
    fn a_fixed_locus_with_more_than_255_alternates_is_rejected() {
        let individuals: Vec<String> = (0..128).map(|i| format!("I{i}")).collect();
        let build = |count: usize| {
            let mut rows = String::new();
            for copy in 0..count {
                // Cuatro bases al azar y una última distinta del ancla `A`.
                let inserted: String = (0..4)
                    .map(|k| char::from(b"ACGT"[(copy >> (2 * k)) & 3]))
                    .chain(std::iter::once('C'))
                    .collect();
                rows.push_str(&format!(
                    "{}\t{}\tchr1\t25\tA\tA{inserted}\n",
                    individuals[copy / 2],
                    copy % 2 + 1
                ));
            }
            let alleles = parse_changes(
                &format!("{CHANGES_HEADER}\n{rows}"),
                &reference_of(BASES),
                &individuals,
                2,
                0,
            )
            .unwrap();
            build_fixed(
                alleles,
                &reference_of(BASES),
                &individuals,
                2,
                &names(&["c.tsv"]),
            )
        };
        assert_eq!(build(255).unwrap().0.sites.len(), 255);
        let error = build(256).unwrap_err();
        assert!(
            error.contains("256 alelos alternativos distintos (máximo 255)"),
            "{error}"
        );
    }

    /// **Secuencia a secuencia, lo mismo que de una vez** (V2-ESC-04): en
    /// tres secuencias, cambios al azar de varias copias (SNP, deleciones e
    /// inserciones, que a menudo se pisan en una copia) de dos fuentes, la
    /// segunda como la forma 3 (`extra`). Agrupados por secuencia y
    /// reunidos en cuanto llega otra, o en el orden en que salen y reunidos
    /// al final, dan la misma matriz (sitios, loci y el alelo de cada
    /// copia), los mismos recuentos, las mismas retenciones y los mismos
    /// cambios que [`build_fixed`] con todo, y el mismo error, el de la
    /// primera secuencia que falla, aunque falle antes otra posterior. Una
    /// secuencia ya reunida que vuelve a aparecer pide volver a empezar.
    /// Muere si una secuencia se reúne sin lo de la forma 3, si los loci no
    /// se desplazan al juntar las secuencias, si gana el primer error que
    /// aparece o el último, o si no se pide volver a empezar.
    #[test]
    fn a_builder_fed_sequence_by_sequence_gives_what_one_build_gives() {
        use crate::reference::Sequence;
        use crate::rng::{RootSeed, uniform_below};
        let seed = RootSeed::from_bytes([19; 32]);
        let mut rng = seed.stream("builder", &[]);
        let reference = Reference {
            sequences: (0..3)
                .map(|index| Sequence {
                    id: format!("chr{}", index + 1),
                    bases: (0..60)
                        .map(|_| b"ACGT"[uniform_below(&mut rng, 4) as usize])
                        .collect(),
                })
                .collect(),
        };
        let individuals = names(&["A", "B", "C"]);
        let sources = names(&["g.vcf", "c.tsv"]);
        let debug = |loaded: &Result<LoadedFixed, String>| match loaded {
            Ok(loaded) => {
                let mut changes: Vec<String> = loaded
                    .changes
                    .iter()
                    .map(|site| format!("{site:?}"))
                    .collect();
                assert!(
                    loaded.changes.is_sorted_by_key(|site| (site.seq, site.pos)),
                    "changes in order"
                );
                changes.sort_unstable();
                format!(
                    "{:?} {:?} {:?} {changes:?}",
                    loaded.matrix, loaded.report, loaded.held
                )
            }
            Err(e) => e.clone(),
        };
        let (mut built, mut failed, mut later_first) = (0, 0, 0);
        for case in 0..300 {
            let mut alleles = Vec::new();
            for line in 0..1 + uniform_below(&mut rng, 30) as usize {
                let seq = uniform_below(&mut rng, 3) as usize;
                let bases = &reference.sequences[seq].bases;
                let pos = uniform_below(&mut rng, 55) as usize;
                let (reference_allele, alternate) = match uniform_below(&mut rng, 3) {
                    0 => (
                        vec![bases[pos]],
                        vec![if bases[pos] == b'A' { b'C' } else { b'A' }],
                    ),
                    1 => (bases[pos..pos + 3].to_vec(), vec![bases[pos]]),
                    _ => (vec![bases[pos]], vec![bases[pos], b'T']),
                };
                let mut carriers: Vec<u32> =
                    (0..6).filter(|_| uniform_below(&mut rng, 3) == 0).collect();
                if carriers.is_empty() {
                    carriers.push(uniform_below(&mut rng, 6) as u32);
                }
                alleles.push(FixedAllele {
                    site: Site {
                        seq,
                        pos,
                        reference: reference_allele,
                        alternate,
                        frequencies: Vec::new(),
                    },
                    carriers,
                    origin: Origin {
                        source: uniform_below(&mut rng, 2) as usize,
                        line: line + 1,
                    },
                });
            }
            let whole = build_fixed(alleles.clone(), &reference, &individuals, 2, &sources).map(
                |(matrix, report)| LoadedFixed {
                    matrix,
                    report,
                    held: held_positions(&alleles, 3),
                    changes: {
                        let mut changes: Vec<Site> =
                            alleles.iter().map(|allele| allele.site.clone()).collect();
                        changes.sort_unstable_by_key(|site| (site.seq, site.pos));
                        changes
                    },
                },
            );
            let expected = debug(&whole);
            if whole.is_ok() {
                built += 1;
            } else {
                failed += 1;
            }
            let (mut read, mut extra): (Vec<FixedAllele>, Vec<FixedAllele>) = alleles
                .iter()
                .cloned()
                .partition(|allele| allele.origin.source == 0);
            extra.sort_by_key(|allele| allele.site.seq);
            // Desordenado, reunido al final.
            let mut builder =
                FixedBuilder::new(&reference, &individuals, 2, &sources, &extra, false, true);
            for allele in read.clone() {
                assert_eq!(builder.push(allele), Flow::Continue);
            }
            assert_eq!(debug(&builder.finish()), expected, "case {case}, ungrouped");
            // Agrupado por secuencia, en orden inverso, reunido al llegar otra.
            read.sort_by_key(|allele| std::cmp::Reverse(allele.site.seq));
            let mut builder =
                FixedBuilder::new(&reference, &individuals, 2, &sources, &extra, true, true);
            for allele in read.clone() {
                assert_eq!(builder.push(allele), Flow::Continue);
            }
            let error_seq = builder.error.as_ref().map(|(seq, _)| *seq);
            let grouped = builder.finish();
            assert_eq!(debug(&grouped), expected, "case {case}, grouped");
            // Un error de una secuencia posterior, visto antes que el de la
            // primera que falla.
            if grouped.is_err() && error_seq.is_some_and(|seq| seq > 0) {
                later_first += 1;
            }
        }
        assert!(built > 50 && failed > 50, "{built} built, {failed} failed");
        assert!(later_first > 5, "{later_first}");
        // Una secuencia ya reunida que vuelve a aparecer.
        let snp = |seq: usize, pos: usize| FixedAllele {
            site: Site {
                seq,
                pos,
                reference: vec![reference.sequences[seq].bases[pos]],
                alternate: vec![if reference.sequences[seq].bases[pos] == b'A' {
                    b'C'
                } else {
                    b'A'
                }],
                frequencies: Vec::new(),
            },
            carriers: vec![0],
            origin: Origin { source: 0, line: 1 },
        };
        let mut builder =
            FixedBuilder::new(&reference, &individuals, 2, &sources, &[], true, false);
        assert_eq!(builder.push(snp(0, 3)), Flow::Continue);
        assert_eq!(builder.push(snp(1, 3)), Flow::Continue);
        assert_eq!(builder.push(snp(0, 9)), Flow::Restart);
    }

    /// **La retención acotada** (enmienda de F1-SNV-07, 24/12/2026): solo
    /// cuentan los cambios que alteran la longitud. Una secuencia con solo
    /// SNP (como las de los fundadores) no retiene nada; con un *indel*, se
    /// retiene hasta él aunque haya SNP después; un cambio complejo de igual
    /// longitud (`AC>GT`) tampoco cuenta. Muere sin el filtro de longitudes
    /// (la primera secuencia retendría hasta su último SNP).
    #[test]
    fn only_changes_that_alter_the_length_hold_the_truth_writer() {
        let allele = |seq, pos, reference: &[u8], alternate: &[u8]| FixedAllele {
            site: Site {
                seq,
                pos,
                reference: reference.to_vec(),
                alternate: alternate.to_vec(),
                frequencies: Vec::new(),
            },
            carriers: vec![0],
            origin: Origin { source: 0, line: 1 },
        };
        let alleles = [
            allele(0, 3, b"A", b"C"),
            allele(0, 9, b"AC", b"GT"),
            allele(1, 2, b"A", b"AT"),
            allele(1, 7, b"G", b"T"),
            allele(2, 4, b"CA", b"C"),
        ];
        assert_eq!(
            held_positions(&alleles, 4),
            vec![None, Some(2), Some(4), None]
        );
    }

    /// Un alelo sin línea de origen (los fundadores de la versión 2) se
    /// nombra por la secuencia y la posición, sin «línea 0» (V2-MUT-06).
    /// Muere si el mensaje vuelve a escribir la línea.
    #[test]
    fn an_origin_without_a_line_is_named_by_its_sequence_and_position() {
        let reference = reference_of(b"ACGTACGTAC");
        let allele = FixedAllele {
            site: Site {
                seq: 0,
                pos: 4,
                reference: b"A".to_vec(),
                alternate: b"G".to_vec(),
                frequencies: Vec::new(),
            },
            carriers: vec![1],
            origin: Origin { source: 0, line: 0 },
        };
        let error = build_fixed(
            vec![allele.clone(), allele],
            &reference,
            &names(&["A"]),
            2,
            &names(&["los fundadores"]),
        )
        .unwrap_err();
        assert!(
            error.contains("lleva dos veces el cambio: chr1:5 A>G («los fundadores») y chr1:5 A>G («los fundadores»)"),
            "{error}"
        );
    }
}
