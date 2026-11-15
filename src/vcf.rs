//! La verdad: un VCF 4.5 faseado multimuestra, normalizado, escrito por
//! flujo locus a locus.
//!
//! **Construcción de un registro.** Los sitios realizados (los que lleva al
//! menos una copia) de un locus compuesto se agrupan por bases compartidas,
//! de forma transitiva; lo solo adyacente no se une. Cada grupo es un
//! registro que cubre la unión de sus `REF` con ancla: el alelo de cada copia
//! sobre ese tramo es la referencia con sus propios sitios aplicados, y los
//! alelos distintos de la referencia son los `ALT`, en orden de bytes. Así
//! una copia cuyo sitio borró otra variante suya nunca aparece con el alelo
//! de referencia en él, y no hace falta el alelo `*`.
//!
//! **Inserción justo antes del ancla de un registro, en la misma copia**
//! (caso límite 18 y deuda DT-066 del programa viejo): si una copia lleva una
//! inserción anclada en la última base de un grupo y un sitio que empieza en
//! la base siguiente, los dos grupos salen en un solo registro, como hacía el
//! programa viejo (`400 TACGGA>CCAT`).
//!
//! **Normalización**, la de `bcftools norm` para un registro multialélico:
//! mientras todos los alelos acaban en la misma base se quita esa base, y si
//! alguno se vacía se antepone a todos la base anterior de la referencia;
//! después se quita el prefijo común mientras todos conserven dos bases. Si
//! un registro normalizado pisa al anterior se funden y se reconstruyen, y
//! se repite hacia atrás hasta que ninguno pise a otro (caso límite 16). Con
//! sitios normalizados eso no ocurre (el sitio realizado que llega al final
//! del registro deja en su copia una última base distinta de la de `REF`);
//! sí con los genotipos por copia sin normalizar (forma 2), donde un *indel*
//! escrito a la derecha de una tira puede alinearse sobre varios registros
//! de otras copias. Por eso un registro no se escribe hasta que ninguno de
//! los que faltan puede llegar a él: el registro de un locus que falta
//! empieza, como muy a la izquierda, donde se alinea su sitio más a la
//! izquierda ([`crate::structural::locus_spans`]), y el de un microsatélite,
//! en su ancla. Ese suelo alinea cada sitio por separado, y con la forma 2
//! no basta: dos cambios sin normalizar de una copia en loci distintos
//! pueden alinearse juntos más a la izquierda que cada uno (`2 A>C` y
//! `3 CC>C` sobre `GACC` son `1 GA>G`; caso límite 105, refutado en la
//! entrega 9). Por eso, mientras quede por delante un locus con cambios de
//! la forma 2, no se escribe nada de su secuencia
//! ([`TruthWriter::hold_unnormalized`]; F1-SNV-07). Un registro con
//! microsatélite tampoco se normaliza y, al fundirse con un grupo pendiente,
//! empieza donde empieza el grupo en bruto, que puede quedar a la izquierda
//! de su registro normalizado: por eso tampoco se escribe un registro que
//! acabe después del inicio en bruto de un pendiente que va detrás ni del
//! locus que llega (`TruthWriter::flush`; caso límite 114, refutado en la
//! revisión de la entrega 9). La forma 3, aunque venga normalizada, se
//! retiene como la 2 (decidido por el responsable el 14/11/2026; caso
//! límite 115): dos cambios suyos de una copia en el mismo locus (una
//! inserción y una deleción en la misma ancla) se combinan en una deleción
//! sin normalizar, que con un SNP de la copia en otro locus se alinea a la
//! izquierda de los dos. Con el resto de partes normalizadas (lo generado y
//! las privadas, que una copia lleva de una en una por locus) el suelo de
//! siempre se sostiene con un argumento y con las búsquedas adversariales
//! de las pruebas, no con una demostración. Si un registro pisara uno ya
//! escrito, la escritura se detiene con un defecto interno, sin escribir
//! nada falso.
//!
//! **Microsatélites (F1-SSR-06 y excepción de F1-VER-02).** El registro de un
//! microsatélite cubre su base de anclaje (la anterior de la referencia) y el
//! tracto entero, y **no se recorta ni se alinea**: recortado, un `ALT` de
//! pocas bases quedaría anotado como el tracto entero. Un sitio de la matriz
//! que comparte una base con ese tramo sin tocar el tracto (un SNV en el
//! ancla, una deleción anclada en su última base) y un microsatélite pegado a
//! otro (el ancla del segundo es la última base del primero, caso límite 29)
//! salen fundidos en el mismo registro, que tampoco se normaliza. Cada `ALT`
//! lleva `RN` (cuántos microsatélites hay en el registro) y, por cada uno,
//! `RUS` (el motivo), `RUL`, `RUC` (bases del tramo del alelo entre la
//! longitud del motivo, con la copia parcial como fracción) y `RB`, sin
//! contar la base de anclaje ni lo que no es tracto. Los cambios de cada
//! copia se aplican sin su base de anclaje ([`crate::matrix::Site::edit`]),
//! de modo que el ancla de un microsatélite puede llevar un SNV y el tracto
//! otro alelo en la misma copia.
//!
//! **Estructurales (F1-EST-03, DA-2).** Cada estructural va en su propio
//! registro ([`crate::structural`]), sin fundirse con las variantes pequeñas
//! que cubre; la fusión sin `*` sigue solo entre SNV. Por eso puede haber
//! varios registros con la misma posición (*aceptado por el responsable el
//! 10/11/2026*): primero el de las variantes pequeñas y después los
//! estructurales, en orden de `REF` y `ALT`. Una copia lleva el alelo `*` en
//! un registro cuya posición borró una deleción estructural suya (o, en el
//! registro de un estructural, una deleción pequeña suya), y 0 si conserva esa
//! base aunque pierda la cola: `bcftools consensus` 1.24 solo se salta un `*`
//! cuando el registro empieza dentro de un cambio que ya aplicó a la copia.
//! En un registro de microsatélite, el `*` lleva `RN=0` y nada en `RUS`,
//! `RUL`, `RUC` ni `RB`; en uno estructural, `.` en `SVLEN` y `CN`. La
//! duplicación dispersa (F1-EST-07) es una inserción en su destino con
//! `ORIGIN=contig:inicio-fin` (base 1, inclusivo), declarado en la cabecera
//! solo si hay alguna. Una duplicación simbólica invertida lleva la marca
//! `INVDUP` (`Flag`), declarada también solo si hay alguna (F1-EST-08, desde
//! la entrega 9).

use std::collections::{BTreeMap, VecDeque};
use std::io::{self, Write};

use crate::matrix::{Draw, Matrix};
use crate::microsatellite::Microsatellite;
use crate::reference::Reference;
use crate::structural::{Plan, SvRecord};

/// Lo que lleva una copia en un registro: un sitio de la matriz, o el alelo
/// de un microsatélite (índice del microsatélite y del alelo).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Carried {
    Site(u32),
    Repeat(u32, u8),
}

/// Un grupo de cambios realizados que sale en un registro. `carriers` lleva
/// `(copia, cambio)`; `start..end` es la unión de los `REF` con ancla, en
/// base 0 (la de un microsatélite es su base de anclaje y el tracto entero);
/// `repeats`, los microsatélites que contiene, en orden.
#[derive(Clone, Debug)]
struct Group {
    seq: usize,
    start: usize,
    end: usize,
    carriers: Vec<(u32, Carried)>,
    repeats: Vec<u32>,
}

/// Un registro ya normalizado.
#[derive(Clone, Debug)]
struct Built {
    group: Group,
    pos: usize,
    reference: Vec<u8>,
    alternates: Vec<Vec<u8>>,
    /// `(copia, índice VCF del alelo)` de las copias que no llevan `REF`.
    alleles: Vec<(u32, u32)>,
    /// `RN`, `RUS`, `RUL`, `RUC` y `RB` de un registro de microsatélite.
    info: Option<String>,
    /// Las copias que llevan `*`: perdieron la base de `pos` por una
    /// deleción estructural suya.
    stars: Vec<u32>,
}

impl Built {
    fn end(&self) -> usize {
        self.pos + self.reference.len()
    }
}

/// Recuentos de la verdad, para `scenario.json`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct TruthStats {
    pub records: u64,
    pub multiallelic_records: u64,
    /// Registros con más de un sitio de la matriz o microsatélite.
    pub fused_records: u64,
    /// Registros que contienen un microsatélite.
    pub repeat_records: u64,
    /// Registros de un estructural, y de ellos los simbólicos.
    pub structural_records: u64,
    pub symbolic_records: u64,
    /// Registros con el alelo `*`.
    pub star_records: u64,
    /// **Copias nulas entre loci** (F1-VER-07, corrección de la entrega 9;
    /// casos límite 102 y 116): copias que llevaban alelo en algún locus de
    /// un registro final (escrito o descartado) y han quedado en él como la
    /// referencia, con algo suministrado en él (un sitio de las formas 2 o 3
    /// o un microsatélite que tomó sus alelos de lo suministrado). Van a
    /// `counts.supplied.net_null_copies`.
    pub net_null_copies: u64,
    /// Las demás copias nulas con un microsatélite en el registro (su alelo
    /// y una variante generada o privada pegada a su tracto que juntos dan
    /// la referencia; caso límite 117). Van a
    /// `counts.microsatellites.net_null_copies`.
    pub microsatellite_null_copies: u64,
    /// Por copia, cuántos loci (de la matriz y microsatélites) llevaba en
    /// los registros donde quedó nula, sea cual sea su origen: se restan de
    /// `alternate_alleles_per_copy`, que cuenta loci con alelo alternativo.
    /// Vacío hasta el primero.
    pub null_loci_per_copy: Vec<u64>,
}

/// Escritor de `truth.vcf.gz`, alimentado locus a locus en orden de inicio
/// de registro.
pub struct TruthWriter<'a, W: Write> {
    out: W,
    matrix: &'a Matrix,
    repeats: &'a [Microsatellite],
    reference: &'a Reference,
    ploidy: usize,
    copies: usize,
    /// Los nombres de las muestras, para los mensajes.
    samples: Vec<String>,
    open: Option<Group>,
    /// Registros normalizados sin escribir, en orden y sin pisarse.
    pending: VecDeque<Built>,
    last_written: Option<(usize, usize)>,
    /// Por locus, `(secuencia, inicio)` más a la izquierda al que puede
    /// llegar un registro de ese locus o de uno posterior; uno más al final.
    floors: Vec<(usize, usize)>,
    /// Lo más a la izquierda que puede empezar un registro aún no cerrado.
    floor: (usize, usize),
    /// El locus siguiente al último añadido.
    next_locus: usize,
    line: Vec<u8>,
    /// Memoria de [`Self::flush`] para el alcance de los pendientes.
    reach: Vec<(usize, usize)>,
    /// Solo en las pruebas: sin el alcance, para contar en la búsqueda los
    /// casos que lo necesitan y comprobar que con él salen los mismos bytes.
    #[cfg(test)]
    without_reach: bool,
    genotypes: Vec<u32>,
    stats: TruthStats,
    structural: Option<&'a Plan>,
    sv_records: Vec<SvRecord>,
    next_sv: usize,
    /// Por registro estructural, las copias que perdieron su posición por
    /// una deleción pequeña suya.
    sv_lost: Vec<Vec<u32>>,
}

impl<'a, W: Write> TruthWriter<'a, W> {
    /// Escribe la cabecera. Con microsatélites declara los campos `INFO` de
    /// repetición de VCF 4.5.
    pub fn new(
        out: W,
        matrix: &'a Matrix,
        repeats: &'a [Microsatellite],
        reference: &'a Reference,
        samples: &[String],
        ploidy: u8,
    ) -> io::Result<Self> {
        Self::with_structural(
            out,
            matrix,
            repeats,
            reference,
            samples,
            ploidy,
            None,
            Vec::new(),
        )
    }

    /// Como [`TruthWriter::new`], con los estructurales: el plan (para el
    /// alelo `*`) y sus registros en orden. Con algún registro, la cabecera
    /// declara `SVTYPE`, `SVLEN`, `END`, `CN` y los alelos simbólicos.
    #[allow(clippy::too_many_arguments)]
    pub fn with_structural(
        mut out: W,
        matrix: &'a Matrix,
        repeats: &'a [Microsatellite],
        reference: &'a Reference,
        samples: &[String],
        ploidy: u8,
        structural: Option<&'a Plan>,
        sv_records: Vec<SvRecord>,
    ) -> io::Result<Self> {
        let mut header = String::new();
        header.push_str("##fileformat=VCFv4.5\n");
        header.push_str(&format!("##source=gps {}\n", crate::VERSION));
        header.push_str("##reference=reference.fa\n");
        for sequence in &reference.sequences {
            header.push_str(&format!(
                "##contig=<ID={},length={}>\n",
                sequence.id,
                sequence.bases.len()
            ));
        }
        if !repeats.is_empty() {
            header.push_str(
                "##INFO=<ID=RN,Number=A,Type=Integer,Description=\"Total number of repeat \
                 sequences in this allele\">\n\
                 ##INFO=<ID=RUS,Number=.,Type=String,Description=\"Repeat unit sequence of the \
                 corresponding repeat sequence\">\n\
                 ##INFO=<ID=RUL,Number=.,Type=Integer,Description=\"Repeat unit length of the \
                 corresponding repeat sequence\">\n\
                 ##INFO=<ID=RUC,Number=.,Type=Float,Description=\"Repeat unit count of \
                 corresponding repeat sequence\">\n\
                 ##INFO=<ID=RB,Number=.,Type=Integer,Description=\"Total number of bases in the \
                 corresponding repeat sequence\">\n",
            );
        }
        if !sv_records.is_empty() {
            header.push_str(
                "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n\
                 ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length of structural variant: \
                 deleted, inserted, inverted or duplicated segment\">\n\
                 ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the longest \
                 variant described in this record\">\n\
                 ##INFO=<ID=CN,Number=A,Type=Float,Description=\"Copy number of the duplicated \
                 segment in the carrying copy\">\n\
                 ##ALT=<ID=DEL,Description=\"Deletion\">\n\
                 ##ALT=<ID=INS,Description=\"Insertion\">\n\
                 ##ALT=<ID=DUP:TANDEM,Description=\"Tandem duplication\">\n\
                 ##ALT=<ID=INV,Description=\"Inversion\">\n",
            );
        }
        if sv_records.iter().any(|record| record.origin.is_some()) {
            header.push_str(
                "##INFO=<ID=ORIGIN,Number=1,Type=String,Description=\"Source region copied by a \
                 dispersed duplication: contig:start-end, 1-based and inclusive\">\n",
            );
        }
        if sv_records.iter().any(|record| record.inverted_duplication) {
            header.push_str(
                "##INFO=<ID=INVDUP,Number=0,Type=Flag,Description=\"The added copy of this \
                 symbolic duplication is inverted and complemented\">\n",
            );
        }
        header.push_str("##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
        header.push_str(
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased genotype, one allele \
             per copy in copy order\">\n",
        );
        header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for sample in samples {
            header.push('\t');
            header.push_str(sample);
        }
        header.push('\n');
        out.write_all(header.as_bytes())?;
        let ploidy = usize::from(ploidy);
        let spans = crate::structural::locus_spans(matrix, reference);
        let mut floors = vec![(usize::MAX, usize::MAX); spans.len() + 1];
        for (index, (seq, start, _)) in spans.into_iter().enumerate().rev() {
            floors[index] = floors[index + 1].min((seq, start));
        }
        Ok(Self {
            out,
            matrix,
            repeats,
            reference,
            ploidy,
            copies: samples.len() * ploidy,
            samples: samples.to_vec(),
            open: None,
            pending: VecDeque::new(),
            last_written: None,
            floors,
            floor: (0, 0),
            next_locus: 0,
            line: Vec::new(),
            reach: Vec::new(),
            #[cfg(test)]
            without_reach: false,
            genotypes: Vec::new(),
            stats: TruthStats::default(),
            structural,
            sv_lost: vec![Vec::new(); sv_records.len()],
            sv_records,
            next_sv: 0,
        })
    }

    /// **Retiene la escritura con lo suministrado por copia** (F1-SNV-07,
    /// decidido por el responsable el 14/11/2026; casos límite 105 y 115).
    /// `held[seq]` es la posición (base 0) del último cambio de las formas 2
    /// y 3 en la secuencia `seq`, si tiene alguno. Dos cambios sin normalizar
    /// de una copia en loci distintos pueden alinearse juntos más a la
    /// izquierda que cada uno (`2 A>C` y `3 CC>C` sobre `GACC` son `1 GA>G`);
    /// con la forma 3, normalizada, pasa lo mismo cuando los cambios de una
    /// copia que comparten bases se combinan en uno sin normalizar (una
    /// inserción y una deleción en la misma ancla que dan una deleción en una
    /// tirada). El suelo de
    /// [`crate::structural::locus_spans`], que alinea cada sitio por
    /// separado, no lo ve: mientras quede por añadir un locus que empieza en
    /// esa posición o antes, el suelo es el principio de la secuencia y no se
    /// escribe ningún registro suyo. Después, el de siempre. Retrasar la
    /// escritura no cambia ningún registro: lo que se escribía sale igual. Se
    /// llama antes de añadir ningún locus.
    pub fn hold_unnormalized(&mut self, held: &[Option<usize>]) {
        debug_assert_eq!(self.next_locus, 0, "before any locus");
        let loci = &self.matrix.loci;
        for index in (0..loci.len()).rev() {
            let site = &self.matrix.sites[loci[index].first];
            let mut floor = self.floors[index].min(self.floors[index + 1]);
            if held
                .get(site.seq)
                .copied()
                .flatten()
                .is_some_and(|last| site.pos <= last)
            {
                floor = floor.min((site.seq, 0));
            }
            self.floors[index] = floor;
        }
    }

    /// Añade el locus `locus` de la matriz con el alelo de cada copia (`0`
    /// es la referencia e `i` su sitio `i`), en el orden de las muestras.
    pub fn push_locus(&mut self, locus: usize, column: &[u8]) -> Result<(), String> {
        debug_assert_eq!(column.len(), self.copies);
        // Ni lo que falta alineado (`floors`) ni el inicio en bruto de este
        // locus, que es el de todo lo que falta: un registro con microsatélite
        // que lo funda empieza ahí (caso límite 114). **Ninguna prueba puede
        // ejercitar este segundo término**: es una red de seguridad. Para que
        // importe, el inicio en bruto del locus tendría que quedar a la
        // izquierda de todos sus sitios alineados y dentro de un registro
        // pendiente; con lo suministrado eso lo impide la retención
        // ([`Self::hold_unnormalized`]), y lo generado y las privadas empiezan
        // en su ancla. Quitarlo no hace fallar ninguna prueba ni búsqueda.
        let first = &self.matrix.sites[self.matrix.loci[locus].first];
        self.floor = self.floors[locus].min((first.seq, first.pos));
        self.next_locus = locus + 1;
        let locus = &self.matrix.loci[locus];
        let mut carriers: Vec<(u32, u32)> = column
            .iter()
            .enumerate()
            .filter(|(_, allele)| **allele > 0)
            .map(|(copy, allele)| (copy as u32, (locus.first + usize::from(*allele) - 1) as u32))
            .collect();
        if carriers.is_empty() {
            return Ok(());
        }
        let mut realized: Vec<u32> = carriers.iter().map(|(_, site)| *site).collect();
        realized.sort_unstable();
        realized.dedup();
        // Grupos de sitios realizados que comparten bases, en orden.
        let sites = &self.matrix.sites;
        let mut groups: Vec<Group> = Vec::new();
        let mut group_of = BTreeMap::new();
        for site_index in realized {
            let site = &sites[site_index as usize];
            match groups.last_mut() {
                Some(group) if site.pos < group.end => group.end = group.end.max(site.end()),
                _ => groups.push(Group {
                    seq: site.seq,
                    start: site.pos,
                    end: site.end(),
                    carriers: Vec::new(),
                    repeats: Vec::new(),
                }),
            }
            group_of.insert(site_index, groups.len() - 1);
        }
        carriers.sort_unstable();
        for (copy, site) in carriers {
            groups[group_of[&site]]
                .carriers
                .push((copy, Carried::Site(site)));
        }
        for group in groups {
            self.push_group(group)?;
        }
        Ok(())
    }

    /// Añade el microsatélite `repeat` con el alelo de cada copia (`0` es el
    /// de la referencia). Su registro cubre la base de anclaje y el tracto.
    pub fn push_repeat(&mut self, repeat: usize, column: &[u8]) -> Result<(), String> {
        debug_assert_eq!(column.len(), self.copies);
        let carriers: Vec<(u32, Carried)> = column
            .iter()
            .enumerate()
            .filter(|(_, allele)| **allele > 0)
            .map(|(copy, allele)| (copy as u32, Carried::Repeat(repeat as u32, *allele)))
            .collect();
        if carriers.is_empty() {
            return Ok(());
        }
        let tract = &self.repeats[repeat].tract;
        self.floor = self.floors[self.next_locus].min((tract.seq, tract.start - 1));
        self.push_group(Group {
            seq: tract.seq,
            start: tract.start - 1,
            end: tract.end,
            carriers,
            repeats: vec![repeat as u32],
        })
    }

    /// Anota que la copia `copy` perdió las bases `[start, end)` de `seq`
    /// por una deleción pequeña suya: lleva `*` en los registros estructurales
    /// que empiezan ahí. Lo decide el registro que se escribe
    /// ([`surely_lost`]), no el sitio de la matriz: el registro fundido y
    /// normalizado puede colocar la deleción en otro sitio (hallazgo grave de
    /// la revisión de la entrega 6b).
    fn mark_lost(&mut self, seq: usize, start: usize, end: usize, copy: u32) {
        let first = self
            .sv_records
            .partition_point(|r| (r.seq, r.pos) < (seq, start));
        for (index, record) in self.sv_records.iter().enumerate().skip(first) {
            if (record.seq, record.pos) >= (seq, end) {
                break;
            }
            self.sv_lost[index].push(copy);
        }
    }

    fn push_group(&mut self, group: Group) -> Result<(), String> {
        match self.open.take() {
            Some(mut open) if self.joins(&open, &group) => {
                open.end = group.end;
                open.carriers.extend(group.carriers);
                open.carriers.sort_unstable();
                self.open = Some(open);
            }
            Some(open) => {
                self.finalize(open)?;
                self.open = Some(group);
            }
            None => self.open = Some(group),
        }
        Ok(())
    }

    /// La regla de la inserción justo antes del ancla, entre sitios de la
    /// matriz: alguna copia lleva una inserción anclada en la última base de
    /// `open` (su cambio es un tramo vacío al final de `open`) y un sitio que
    /// empieza en la primera de `next`.
    fn joins(&self, open: &Group, next: &Group) -> bool {
        if open.seq != next.seq
            || open.end != next.start
            || !open.repeats.is_empty()
            || !next.repeats.is_empty()
        {
            return false;
        }
        let sites = &self.matrix.sites;
        let site = |carried: &Carried| match carried {
            Carried::Site(index) => Some(&sites[*index as usize]),
            Carried::Repeat(..) => None,
        };
        next.carriers.iter().any(|(copy, carried)| {
            site(carried).is_some_and(|first| first.pos == next.start)
                && open.carriers.iter().any(|(other, inserted)| {
                    other == copy
                        && site(inserted).is_some_and(|inserted| {
                            let (start, end, _) = inserted.edit();
                            start == end && start == open.end
                        })
                })
        })
    }

    /// Normaliza el registro de `group` y lo funde con los pendientes que
    /// pisa, hacia atrás, hasta que no pise ninguno (caso límite 16); después
    /// escribe los pendientes a los que ya no puede llegar ningún registro.
    fn finalize(&mut self, group: Group) -> Result<(), String> {
        if let Some(mut built) = self.build(group)? {
            while let Some(last) = self.pending.back()
                && last.group.seq == built.group.seq
                && built.pos < last.end()
            {
                let last = self.pending.pop_back().expect("checked above");
                let mut carriers = last.group.carriers;
                carriers.extend(built.group.carriers);
                carriers.sort_unstable();
                let mut repeats = last.group.repeats;
                repeats.extend(built.group.repeats);
                repeats.sort_unstable();
                repeats.dedup();
                let merged = Group {
                    seq: last.group.seq,
                    start: last.group.start.min(built.group.start),
                    end: last.group.end.max(built.group.end),
                    carriers,
                    repeats,
                };
                let Some(rebuilt) = self.build(merged)? else {
                    return self.flush();
                };
                built = rebuilt;
            }
            if let Some((seq, end)) = self.last_written
                && seq == built.group.seq
                && built.pos < end
            {
                return Err(format!(
                    "defecto interno: un registro normalizado en {}:{} pisa uno ya escrito",
                    self.reference.sequences[seq].id,
                    built.pos + 1
                ));
            }
            self.pending.push_back(built);
        }
        self.flush()
    }

    /// Escribe los registros pendientes que acaban antes de [`Self::floor`] y
    /// del **alcance** de los pendientes que van detrás: el inicio en bruto de
    /// su grupo ([`Group::start`]). Un registro con microsatélite no se
    /// normaliza y, al fundirse con un pendiente, empieza donde empieza el
    /// grupo de este, que puede quedar a la izquierda de su registro
    /// normalizado (un genotipo de la forma 2 con bases de contexto, o un
    /// locus compuesto que la forma 3 reescribe sobre todo su tramo); si el
    /// registro de delante ya estuviera escrito, el fundido lo pisaría (caso
    /// límite 114). Retrasar la escritura no cambia ningún registro.
    fn flush(&mut self) -> Result<(), String> {
        if !self
            .pending
            .front()
            .is_some_and(|first| (first.group.seq, first.end()) <= self.floor)
        {
            return Ok(());
        }
        // `reach[i]`: el menor inicio en bruto de los pendientes desde `i`.
        self.reach.clear();
        let mut lowest = (usize::MAX, usize::MAX);
        for built in self.pending.iter().rev() {
            lowest = lowest.min((built.group.seq, built.group.start));
            self.reach.push(lowest);
        }
        self.reach.reverse();
        // El alcance solo cuenta mientras pueda llegar algo más a la secuencia
        // del registro: si el suelo ya está en una secuencia posterior (o al
        // final), nada puede fundirse con los pendientes de la suya.
        #[cfg(test)]
        let ignore_reach = self.without_reach;
        #[cfg(not(test))]
        let ignore_reach = false;
        let mut index = 0;
        while let Some(first) = self.pending.front()
            && (first.group.seq, first.end()) <= self.floor
            && (ignore_reach
                || self.floor.0 > first.group.seq
                || (first.group.seq, first.end())
                    <= self
                        .reach
                        .get(index + 1)
                        .copied()
                        .unwrap_or((usize::MAX, usize::MAX)))
        {
            let first = self.pending.pop_front().expect("checked above");
            self.write(&first)?;
            index += 1;
        }
        Ok(())
    }

    /// El cambio que lleva una copia, sin base de anclaje.
    fn edit(&self, carried: Carried) -> (usize, usize, &'a [u8]) {
        match carried {
            Carried::Site(index) => self.matrix.sites[index as usize].edit(),
            Carried::Repeat(repeat, allele) => {
                let repeat = &self.repeats[repeat as usize];
                (
                    repeat.tract.start,
                    repeat.tract.end,
                    &repeat.alleles[usize::from(allele)],
                )
            }
        }
    }

    /// El registro de un grupo, o `None` si ninguna copia difiere de la
    /// referencia sobre su tramo. Un registro con microsatélites no se
    /// normaliza (F1-VER-02, excepción): lleva su base de anclaje y el tracto
    /// entero. Un grupo descartado cuenta sus copias nulas
    /// ([`Self::count_null`]).
    fn build(&mut self, group: Group) -> Result<Option<Built>, String> {
        let bases = &self.reference.sequences[group.seq].bases;
        let reference = &bases[group.start..group.end];
        let mut per_copy: Vec<(u32, Vec<u8>)> = Vec::new();
        let mut index = 0;
        let mut edits: Vec<(usize, usize, &[u8])> = Vec::new();
        while index < group.carriers.len() {
            let copy = group.carriers[index].0;
            edits.clear();
            while index < group.carriers.len() && group.carriers[index].0 == copy {
                edits.push(self.edit(group.carriers[index].1));
                index += 1;
            }
            edits.sort_by_key(|(start, end, _)| (*start, *end));
            let mut allele = Vec::with_capacity(reference.len() + 8);
            let mut cursor = group.start;
            for (start, end, new) in &edits {
                allele.extend_from_slice(&bases[cursor..*start]);
                allele.extend_from_slice(new);
                cursor = *end;
            }
            allele.extend_from_slice(&bases[cursor..group.end]);
            if allele != reference {
                per_copy.push((copy, allele));
            }
        }
        if per_copy.is_empty() {
            // Descartado: es el registro final de todas sus copias (las dos
            // llamadas lo descartan sin fundirlo más).
            self.count_null(&group, &[]);
            return Ok(None);
        }
        let mut distinct: Vec<Vec<u8>> = per_copy.iter().map(|(_, a)| a.clone()).collect();
        distinct.sort_unstable();
        distinct.dedup();
        let mut alleles = Vec::with_capacity(distinct.len() + 1);
        alleles.push(reference.to_vec());
        alleles.extend(distinct.iter().cloned());
        let (pos, normalized) = if group.repeats.is_empty() {
            normalize(bases, group.start, alleles)
        } else {
            (group.start, alleles)
        };
        let mut alternates: Vec<(Vec<u8>, &Vec<u8>)> = normalized[1..]
            .iter()
            .cloned()
            .zip(distinct.iter())
            .collect();
        alternates.sort_unstable();
        let index_of: BTreeMap<&Vec<u8>, u32> = alternates
            .iter()
            .enumerate()
            .map(|(index, (_, original))| (*original, index as u32 + 1))
            .collect();
        let copy_alleles: Vec<(u32, u32)> = per_copy
            .iter()
            .map(|(copy, allele)| (*copy, index_of[allele]))
            .collect();
        let mut stars: Vec<u32> = match self.structural {
            Some(plan) => plan.deleted_at(group.seq, pos).collect(),
            None => Vec::new(),
        };
        stars.sort_unstable();
        stars.dedup();
        // Una copia que lleva alelo y además `*` (una deleción estructural
        // suya borró la `POS`) no llega a escribirse: la detiene
        // [`Self::check_structural`] al escribir el registro final.
        let info = (!group.repeats.is_empty())
            .then(|| self.repeat_info(&group, &alternates, &per_copy, !stars.is_empty()));
        Ok(Some(Built {
            pos,
            reference: normalized[0].clone(),
            alternates: alternates.into_iter().map(|(alt, _)| alt).collect(),
            alleles: copy_alleles,
            info,
            stars,
            group,
        }))
    }

    /// `RN`, `RUS`, `RUL`, `RUC` y `RB` de cada `ALT`: una secuencia repetida
    /// por microsatélite del registro, con el tramo del alelo que lleva la
    /// primera copia con ese `ALT` (sin la base de anclaje ni lo que no es
    /// tracto).
    fn repeat_info(
        &self,
        group: &Group,
        alternates: &[(Vec<u8>, &Vec<u8>)],
        per_copy: &[(u32, Vec<u8>)],
        star: bool,
    ) -> String {
        let (mut rn, mut rus, mut rul, mut ruc, mut rb) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (_, original) in alternates {
            let copy = per_copy
                .iter()
                .find(|(_, allele)| allele == *original)
                .map(|(copy, _)| *copy)
                .expect("every ALT is carried");
            rn.push(group.repeats.len().to_string());
            for repeat in &group.repeats {
                let allele = group
                    .carriers
                    .iter()
                    .find_map(|(other, carried)| match carried {
                        Carried::Repeat(r, a) if *other == copy && r == repeat => Some(*a),
                        _ => None,
                    })
                    .unwrap_or(0);
                let microsatellite = &self.repeats[*repeat as usize];
                let length = microsatellite.alleles[usize::from(allele)].len();
                let period = microsatellite.tract.motif.len();
                rus.push(String::from_utf8_lossy(&microsatellite.tract.motif).into_owned());
                rul.push(period.to_string());
                ruc.push((length as f64 / period as f64).to_string());
                rb.push(length.to_string());
            }
        }
        if star {
            rn.push("0".to_owned());
        }
        format!(
            "RN={};RUS={};RUL={};RUC={};RB={}",
            rn.join(","),
            rus.join(","),
            rul.join(","),
            ruc.join(","),
            rb.join(",")
        )
    }

    /// Anota las copias de `group` que llevaban alelo en alguno de sus loci
    /// y no están en `kept` (las que no llevan `REF` en el registro final):
    /// han quedado como la referencia (F1-VER-07, caso límite 102). Se llama
    /// solo con el registro final, al escribirlo o al descartarlo, nunca en
    /// los pasos intermedios de una fusión. Sus loci se restan siempre de
    /// `alternate_alleles_per_copy`. La copia se cuenta (decidido por el
    /// responsable el 14/11/2026): en lo suministrado si alguno de esos loci
    /// lo es (un sitio de las formas 2 o 3, o un microsatélite cuyos alelos
    /// vienen de lo suministrado: los dos son [`Draw::Fixed`]; **ninguna
    /// prueba ejercita** el del microsatélite sin un sitio suministrado en el
    /// mismo registro, porque lo generado y las privadas no tocan un tracto
    /// ni su ancla, y quitarlo no hace fallar nada); si no, en los
    /// microsatélites si el registro lleva uno. Una copia nula solo con sitios
    /// generados o privados no se ha visto en ninguna búsqueda (son
    /// normalizados, uno por locus): se resta, pero no se cuenta en ningún
    /// campo.
    fn count_null(&mut self, group: &Group, kept: &[(u32, u32)]) {
        let carriers = &group.carriers;
        // `carriers` va en orden de copia y `kept` sale de ellas en el mismo
        // orden: casi siempre todas las copias siguen llevando su alelo, y
        // basta con contarlas (sin esto, la comparación copia a copia era
        // cuadrática en los portadores y R2 tardaba un 50 % más).
        let distinct = 1 + carriers
            .windows(2)
            .filter(|pair| pair[0].0 != pair[1].0)
            .count();
        if carriers.is_empty() || distinct == kept.len() {
            return;
        }
        let loci = &self.matrix.loci;
        let mut kept = kept.iter().map(|(copy, _)| *copy).peekable();
        let mut index = 0;
        while index < carriers.len() {
            let copy = carriers[index].0;
            let first = index;
            while index < carriers.len() && carriers[index].0 == copy {
                index += 1;
            }
            while kept.next_if(|other| *other < copy).is_some() {}
            if kept.peek() == Some(&copy) {
                continue;
            }
            let supplied = carriers[first..index]
                .iter()
                .any(|(_, carried)| match carried {
                    Carried::Site(site) => matches!(
                        loci[loci.partition_point(|locus| locus.last <= *site as usize)].draw,
                        Draw::Fixed(_)
                    ),
                    Carried::Repeat(repeat, _) => {
                        matches!(self.repeats[*repeat as usize].draw, Draw::Fixed(_))
                    }
                });
            let repeat = carriers[first..index]
                .iter()
                .any(|(_, carried)| matches!(carried, Carried::Repeat(..)));
            let mut carried: Vec<(bool, usize)> = carriers[first..index]
                .iter()
                .map(|(_, carried)| match carried {
                    Carried::Site(site) => (
                        false,
                        loci.partition_point(|locus| locus.last <= *site as usize),
                    ),
                    Carried::Repeat(repeat, _) => (true, *repeat as usize),
                })
                .collect();
            carried.sort_unstable();
            carried.dedup();
            let counts = &mut self.stats.null_loci_per_copy;
            if counts.is_empty() {
                counts.resize(self.copies, 0);
            }
            counts[copy as usize] += carried.len() as u64;
            if supplied {
                self.stats.net_null_copies += 1;
            } else if repeat {
                self.stats.microsatellite_null_copies += 1;
            }
        }
    }

    /// **La red de los estructurales** (hallazgo grave de la revisión de la
    /// versión 0.5.0): ninguna copia lleva alelo en un registro pequeño que
    /// pisa la huella de un estructural suyo, salvo un SNP en su base de
    /// anclaje o lo que cae del todo en lo que conserva el cuerpo de una
    /// duplicación ([`Plan::touching`]). El plan lo anula de antemano con el
    /// envoltorio de cada variante; si un registro saliera de él (como
    /// salían los cambios suministrados de una copia que se combinan más a la
    /// izquierda que cada uno), `bcftools consensus` no rehará la copia, y
    /// la escritura se detiene en vez de escribir una verdad falsa. Se
    /// comprueba sobre el registro que se escribe, el definitivo: los
    /// intermedios de una fusión pueden quedar en otro sitio. Cubre también
    /// la copia cuya deleción estructural borró la `POS` del registro.
    fn check_structural(&self, built: &Built) -> Result<(), String> {
        let Some(plan) = self.structural else {
            return Ok(());
        };
        for (copy, structural, snp_allowed) in
            plan.touching(built.group.seq, built.pos, built.end())
        {
            let Ok(found) = built.alleles.binary_search_by_key(&copy, |(c, _)| *c) else {
                continue;
            };
            let allele = &built.alternates[built.alleles[found].1 as usize - 1];
            if snp_allowed && allele.len() == 1 {
                continue;
            }
            let sequence = &self.reference.sequences[built.group.seq].id;
            let ploidy = self.ploidy as u32;
            return Err(format!(
                "defecto interno: la verdad no describiría la copia {} de {}: su registro en \
                 {sequence}:{} pisa la huella del estructural {} anclado en {}:{} de esa misma \
                 copia, que debía haberlo anulado; no se escribe una verdad falsa. Suele venir \
                 de cambios suministrados de esa copia que juntos se alinean más a la izquierda \
                 que cada uno: revise los de esa copia cerca de esa posición",
                copy % ploidy + 1,
                self.samples[(copy / ploidy) as usize],
                built.pos + 1,
                structural.class.code(),
                self.reference.sequences[structural.seq].id,
                structural.anchor + 1
            ));
        }
        Ok(())
    }

    fn write(&mut self, built: &Built) -> Result<(), String> {
        self.check_structural(built)?;
        self.count_null(&built.group, &built.alleles);
        self.flush_structural_before(built.group.seq, built.pos)?;
        // Un registro de microsatélite no da `*` (qué unidad se pierde es
        // ambiguo, F1-VER-04).
        if !self.sv_records.is_empty() && built.info.is_none() {
            for (copy, allele) in &built.alleles {
                let alternate = &built.alternates[*allele as usize - 1];
                let (start, end) = surely_lost(&built.reference, alternate);
                if start < end {
                    self.mark_lost(built.group.seq, built.pos + start, built.pos + end, *copy);
                }
            }
        }
        let sequence = &self.reference.sequences[built.group.seq];
        self.line.clear();
        self.line.extend_from_slice(sequence.id.as_bytes());
        self.line.push(b'\t');
        self.line
            .extend_from_slice((built.pos + 1).to_string().as_bytes());
        self.line.extend_from_slice(b"\t.\t");
        self.line.extend_from_slice(&built.reference);
        self.line.push(b'\t');
        for (index, alternate) in built.alternates.iter().enumerate() {
            if index > 0 {
                self.line.push(b',');
            }
            self.line.extend_from_slice(alternate);
        }
        if !built.stars.is_empty() {
            self.line.extend_from_slice(b",*");
        }
        self.line.extend_from_slice(b"\t.\tPASS\t");
        match &built.info {
            Some(info) => self.line.extend_from_slice(info.as_bytes()),
            None => self.line.push(b'.'),
        }
        self.line.extend_from_slice(b"\tGT");
        self.genotypes.clear();
        self.genotypes.resize(self.copies, 0);
        for (copy, allele) in &built.alleles {
            self.genotypes[*copy as usize] = *allele;
        }
        let star = built.alternates.len() as u32 + 1;
        for copy in &built.stars {
            self.genotypes[*copy as usize] = star;
        }
        for (copy, allele) in self.genotypes.iter().enumerate() {
            self.line
                .push(if copy % self.ploidy == 0 { b'\t' } else { b'|' });
            push_number(&mut self.line, *allele);
        }
        self.line.push(b'\n');
        if built.reference == b"N" && built.alternates.iter().any(|a| a.len() == 1) {
            return Err(format!(
                "defecto interno: SNP con REF=N en {}:{}",
                sequence.id,
                built.pos + 1
            ));
        }
        self.out
            .write_all(&self.line)
            .map_err(|e| format!("no se puede escribir la verdad: {e}"))?;
        self.stats.records += 1;
        if built.alternates.len() + usize::from(!built.stars.is_empty()) > 1 {
            self.stats.multiallelic_records += 1;
        }
        if !built.stars.is_empty() {
            self.stats.star_records += 1;
        }
        if !built.group.repeats.is_empty() {
            self.stats.repeat_records += 1;
        }
        let mut items: Vec<Carried> = built
            .group
            .carriers
            .iter()
            .map(|(_, carried)| match carried {
                Carried::Repeat(repeat, _) => Carried::Repeat(*repeat, 0),
                site => *site,
            })
            .collect();
        items.sort_unstable();
        items.dedup();
        if items.len() > 1 {
            self.stats.fused_records += 1;
        }
        self.last_written = Some((built.group.seq, built.end()));
        Ok(())
    }

    /// Cierra el último grupo y el último registro y devuelve el destino.
    pub fn finish(mut self) -> Result<(W, TruthStats), String> {
        self.floor = (usize::MAX, usize::MAX);
        if let Some(open) = self.open.take() {
            self.finalize(open)?;
        }
        self.flush()?;
        self.flush_structural_before(usize::MAX, usize::MAX)?;
        Ok((self.out, self.stats))
    }

    /// Escribe los registros estructurales que van antes de `(seq, pos)`: los
    /// de una posición menor (los de la misma van detrás del de variantes
    /// pequeñas).
    fn flush_structural_before(&mut self, seq: usize, pos: usize) -> Result<(), String> {
        while let Some(record) = self.sv_records.get(self.next_sv)
            && (record.seq, record.pos) < (seq, pos)
        {
            let index = self.next_sv;
            self.next_sv += 1;
            self.write_structural(index)?;
        }
        Ok(())
    }

    fn write_structural(&mut self, index: usize) -> Result<(), String> {
        let record = &self.sv_records[index];
        let mut stars: Vec<u32> = self
            .structural
            .map(|plan| plan.deleted_at(record.seq, record.pos).collect())
            .unwrap_or_default();
        stars.extend(&self.sv_lost[index]);
        stars.sort_unstable();
        stars.dedup();
        // La copia que lleva el estructural no puede perder su posición:
        // otro estructural suyo no la pisa (se rechaza al leerlo o sortearlo)
        // y una deleción pequeña suya que la borrara pisa su huella, y la
        // detiene antes [`Self::check_structural`]. **Ninguna prueba puede
        // ejercitar esta guarda**: es una red, y antes, en vez de detenerse,
        // callaba la incoherencia quitando el `*` (revisión de la versión
        // 0.5.0).
        if let Some(copy) = stars
            .iter()
            .find(|copy| record.carriers.binary_search(copy).is_ok())
        {
            return Err(format!(
                "defecto interno: la copia {} lleva el estructural de {}:{} y también perdió esa \
                 base",
                copy + 1,
                self.reference.sequences[record.seq].id,
                record.pos + 1
            ));
        }
        let star = !stars.is_empty();
        let sequence = &self.reference.sequences[record.seq];
        let line = &mut self.line;
        line.clear();
        line.extend_from_slice(sequence.id.as_bytes());
        line.push(b'\t');
        line.extend_from_slice((record.pos + 1).to_string().as_bytes());
        line.extend_from_slice(b"\t.\t");
        line.extend_from_slice(&record.reference);
        line.push(b'\t');
        line.extend_from_slice(&record.alternate);
        if star {
            line.extend_from_slice(b",*");
        }
        let missing = if star { ",." } else { "" };
        let mut info = format!("SVTYPE={};SVLEN={}{missing}", record.svtype, record.svlen);
        if let Some(end) = record.end {
            info.push_str(&format!(";END={end}"));
        }
        if let Some(copies) = record.copy_number {
            info.push_str(&format!(";CN={copies}{missing}"));
        }
        if let Some((seq, first, last)) = record.origin {
            info.push_str(&format!(
                ";ORIGIN={}:{}-{}",
                self.reference.sequences[seq].id,
                first + 1,
                last + 1
            ));
        }
        if record.inverted_duplication {
            info.push_str(";INVDUP");
        }
        line.extend_from_slice(b"\t.\tPASS\t");
        line.extend_from_slice(info.as_bytes());
        line.extend_from_slice(b"\tGT");
        self.genotypes.clear();
        self.genotypes.resize(self.copies, 0);
        for copy in &record.carriers {
            self.genotypes[*copy as usize] = 1;
        }
        for copy in &stars {
            self.genotypes[*copy as usize] = 2;
        }
        for (copy, allele) in self.genotypes.iter().enumerate() {
            line.push(if copy % self.ploidy == 0 { b'\t' } else { b'|' });
            push_number(line, *allele);
        }
        line.push(b'\n');
        self.out
            .write_all(&self.line)
            .map_err(|e| format!("no se puede escribir la verdad: {e}"))?;
        self.stats.records += 1;
        self.stats.structural_records += 1;
        if record.is_symbolic() {
            self.stats.symbolic_records += 1;
        }
        if star {
            self.stats.multiallelic_records += 1;
            self.stats.star_records += 1;
        }
        Ok(())
    }
}

/// **Las bases que pierde con seguridad** una copia con el alelo `alternate`
/// en un registro de `reference`, como tramo `[inicio, fin)` relativo a la
/// `POS` (vacío si ninguna). Solo una deleción pura pierde bases: un alelo
/// que se obtiene de `REF` borrando `n` bases seguidas. Si el borrado puede ir
/// en varios sitios (en una tirada), las colocaciones posibles son seguidas,
/// de la de más a la izquierda (`REF` y `ALT` comparten el sufijo más
/// largo) a la de más a la derecha (comparten el prefijo más largo), y solo
/// se pierde con seguridad lo que borran todas: en `TTG>TG`, nada (la `T`
/// borrada puede ser cualquiera de las dos y la copia conserva la base de la
/// `POS`); en `TTTATG>G`, las cinco primeras, también la de la `POS`.
fn surely_lost(reference: &[u8], alternate: &[u8]) -> (usize, usize) {
    if alternate.len() >= reference.len() {
        return (0, 0);
    }
    let deleted = reference.len() - alternate.len();
    let prefix = reference
        .iter()
        .zip(alternate)
        .take_while(|(r, a)| r == a)
        .count();
    let suffix = reference
        .iter()
        .rev()
        .zip(alternate.iter().rev())
        .take_while(|(r, a)| r == a)
        .count();
    if prefix + suffix < alternate.len() {
        return (0, 0);
    }
    let rightmost = prefix.min(alternate.len());
    let leftmost = alternate.len() - suffix.min(alternate.len());
    (rightmost, (leftmost + deleted).max(rightmost))
}

fn push_number(line: &mut Vec<u8>, value: u32) {
    if value < 10 {
        line.push(b'0' + value as u8);
    } else {
        line.extend_from_slice(value.to_string().as_bytes());
    }
}

/// Normaliza un registro multialélico como `bcftools norm`: devuelve la
/// nueva posición (base 0) y los alelos, en el mismo orden.
pub(crate) fn normalize(
    bases: &[u8],
    mut pos: usize,
    mut alleles: Vec<Vec<u8>>,
) -> (usize, Vec<Vec<u8>>) {
    loop {
        let last = alleles[0].last().copied();
        if last.is_none() || alleles.iter().any(|allele| allele.last().copied() != last) {
            break;
        }
        let min_len = alleles.iter().map(Vec::len).min().unwrap_or(0);
        if min_len <= 1 && pos == 0 {
            break;
        }
        let mut pad = false;
        for allele in &mut alleles {
            allele.pop();
            pad |= allele.is_empty();
        }
        if pad {
            pos -= 1;
            for allele in &mut alleles {
                allele.insert(0, bases[pos]);
            }
        }
    }
    let mut trim = 0;
    loop {
        let min_len = alleles.iter().map(|a| a.len() - trim).min().unwrap_or(0);
        if min_len <= 1 || alleles.iter().any(|a| a[trim] != alleles[0][trim]) {
            break;
        }
        trim += 1;
    }
    for allele in &mut alleles {
        allele.drain(..trim);
    }
    (pos + trim, alleles)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::individual::apply_sites;
    use crate::matrix::tests::{reference_of, site};
    use crate::matrix::{Site, build};
    use crate::rng::{RootSeed, uniform_below};

    /// Registros como texto: `(pos base 1, REF, ALT, GT de cada muestra)`.
    pub(crate) fn records(
        bases: &[u8],
        sites: Vec<Site>,
        ploidy: u8,
        copies: &[&[usize]],
    ) -> Vec<(usize, String, String, Vec<String>)> {
        let reference = reference_of(bases);
        let matrix = build(sites, &reference, false).unwrap();
        let samples: Vec<String> = (0..copies.len() / usize::from(ploidy))
            .map(|i| format!("S{i}"))
            .collect();
        let mut writer =
            TruthWriter::new(Vec::new(), &matrix, &[], &reference, &samples, ploidy).unwrap();
        for (locus_index, locus) in matrix.loci.iter().enumerate() {
            let column: Vec<u8> = copies
                .iter()
                .map(|carried| {
                    carried
                        .iter()
                        .find(|site| (locus.first..locus.last).contains(*site))
                        .map_or(0, |site| (site - locus.first + 1) as u8)
                })
                .collect();
            writer.push_locus(locus_index, &column).unwrap();
        }
        let (out, _) = writer.finish().unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                (
                    fields[1].parse().unwrap(),
                    fields[3].to_owned(),
                    fields[4].to_owned(),
                    fields[9..].iter().map(|s| (*s).to_owned()).collect(),
                )
            })
            .collect()
    }

    /// Caso límite 14: la copia cuya deleción borró el sitio de un SNP de
    /// otra copia no sale con el alelo de referencia en él: un solo registro.
    /// Lo garantizan dos mecanismos: la agrupación por bases compartidas y,
    /// detrás, la fusión de un registro que pisa al anterior. La prueba solo
    /// muere si faltan los dos (verificado el 09/11/2026): quitar uno solo no
    /// es un defecto observable.
    #[test]
    fn a_snp_inside_another_copys_deletion_is_fused_into_one_record() {
        let sites = vec![site(2, "CGT", "C", 0.3), site(3, "G", "A", 0.3)];
        let out = records(b"ACGTACGTAC", sites, 2, &[&[0], &[1], &[], &[]]);
        assert_eq!(
            out,
            [(
                2,
                "CGT".into(),
                "C,CAT".into(),
                vec!["1|2".into(), "0|0".into()]
            )]
        );
    }

    /// Caso límite 15: deleciones de copias distintas que se pisan se funden
    /// de forma transitiva (A pisa B, B pisa C); lo solo adyacente no.
    #[test]
    fn overlapping_deletions_fuse_transitively_and_adjacent_ones_do_not() {
        let bases = b"GACTGCATGCAGTCAGT";
        let sites = vec![
            site(2, "ACT", "A", 0.2), // 2-4
            site(4, "TGC", "T", 0.2), // 4-6, pisa la anterior
            site(6, "CAT", "C", 0.2), // 6-8, pisa la anterior y no la primera
            site(9, "GCA", "G", 0.2), // 9-11, adyacente: registro aparte
        ];
        let out = records(bases, sites, 1, &[&[0], &[1], &[2], &[3]]);
        assert_eq!(out.len(), 2, "{out:?}");
        // El prefijo común `A` se recorta: el registro empieza en la 3.
        assert_eq!(out[0].0, 3);
        assert_eq!(out[0].1, "CTGCAT");
        assert_eq!(out[0].2, "CTAT,CTGC,GCAT");
        assert_eq!(
            out[1],
            (
                9,
                "GCA".into(),
                "G".into(),
                vec!["0".into(), "0".into(), "0".into(), "1".into()]
            )
        );
    }

    /// Caso límite 15, dentro de **un mismo locus compuesto**: A (`2 ACT>A`),
    /// B (`4 TGC>T`) y C (`5 G>A`) forman un locus por solaparse, pero B no
    /// lleva ninguna copia y los sitios realizados A (2-4) y C (5) solo son
    /// adyacentes: dos registros, no uno `3 CTG>CTA,G`.
    #[test]
    fn adjacent_realized_sites_of_one_composite_locus_are_not_fused() {
        let gts = |values: [&str; 4]| values.iter().map(|v| (*v).to_owned()).collect::<Vec<_>>();
        let bases = b"GACTGCATGCAGTCAGT";
        let sites = vec![
            site(2, "ACT", "A", 0.2),
            site(4, "TGC", "T", 0.2),
            site(5, "G", "A", 0.2),
        ];
        let out = records(bases, sites, 1, &[&[0], &[2], &[], &[]]);
        assert_eq!(
            out,
            [
                (2, "ACT".into(), "A".into(), gts(["1", "0", "0", "0"])),
                (5, "G".into(), "A".into(), gts(["0", "1", "0", "0"])),
            ]
        );
    }

    /// Caso límite 16: un registro que al normalizarse pisa al anterior se
    /// funde con él. **Con sitios normalizados no ocurre** (ver la cabecera
    /// del módulo): la prueba lo provoca con una deleción sin alinear (`4
    /// TT>T` en una tira de T), que el generador y el TSV nunca dejan pasar.
    #[test]
    fn a_record_shifted_onto_its_neighbour_is_merged_with_it() {
        let bases = b"GATTTTC";
        let sites = vec![site(2, "A", "C", 0.3), site(4, "TT", "T", 0.3)];
        let out = records(bases, sites, 1, &[&[0], &[1], &[]]);
        assert_eq!(
            out,
            [(
                2,
                "AT".into(),
                "A,CT".into(),
                vec!["2".into(), "1".into(), "0".into()]
            )]
        );
    }

    /// Caso límite 16 con la fusión repetida (hallazgo medio de la revisión
    /// de cierre, área de estructurales y verdad): la deleción sin alinear
    /// `9 TT>T` de la copia 2 se alinea en el ancla `A` de la tira, pisa el
    /// SNP `5 T>G` de la copia 1; fundidos, el registro empieza en la 4 y
    /// pisa el SNP `4 T>C` de la copia 0, con el que se funde otra vez. Antes
    /// se fundía una sola vez y `gps run` abortaba con «defecto interno».
    #[test]
    fn a_record_merged_onto_its_neighbour_merges_again_with_the_one_before() {
        let bases = b"GATTTTTTTTCGATCG";
        let sites = vec![
            site(4, "T", "C", 0.3),
            site(5, "T", "G", 0.3),
            site(9, "TT", "T", 0.3),
        ];
        let out = records(bases, sites, 2, &[&[0], &[1], &[2], &[]]);
        assert_eq!(
            out,
            [(
                4,
                "TT".into(),
                "CT,T,TG".into(),
                vec!["1|3".into(), "2|0".into()]
            )]
        );
    }

    /// Caso límite 16 con una cadena de cinco registros: en una repetición
    /// de `CAG`, cinco copias llevan cada una un *indel* o un SNP sin alinear
    /// (`3 C>CA`, `4 A>AG`, `5 G>GCA`, `6 C>A` y `7 AGCA>A`), que salen en
    /// cinco loci sin bases compartidas. La deleción de la 7 se alinea sobre
    /// el registro de la 6, y cada fusión se normaliza sobre el anterior: la
    /// fusión se repite cuatro veces, hacia atrás, hasta la 3, y sale un solo
    /// registro (comprobado a mano copia a copia). Muere si se funde una sola
    /// vez, o menos de cuatro, y si un registro se escribe antes de saber que
    /// ninguno de los que faltan puede llegar a él.
    #[test]
    fn a_chain_of_records_merges_backwards_until_none_overlaps() {
        let bases = b"GCCAGCAGCAGCAGCG";
        let sites = vec![
            site(3, "C", "CA", 0.3),
            site(4, "A", "AG", 0.3),
            site(5, "G", "GCA", 0.3),
            site(6, "C", "A", 0.3),
            site(7, "AGCA", "A", 0.3),
        ];
        let out = records(bases, sites, 1, &[&[0], &[1], &[2], &[3], &[4], &[]]);
        assert_eq!(
            out,
            [(
                3,
                "CAGC".into(),
                "C,CAAGC,CAGA,CAGCAC,CAGGC".into(),
                ["2", "5", "4", "3", "1", "0"].map(String::from).to_vec()
            )]
        );
    }

    /// Caso límite 18: inserción justo antes del ancla de una deleción en la
    /// misma copia (`399 G>GCCA` y `400 TACGGA>T`): un solo registro, como el
    /// programa viejo (`400 TACGGA>CCAT`). Otra copia con solo la deleción
    /// queda en el mismo registro.
    #[test]
    fn an_insertion_just_before_a_deletion_anchor_is_fused_like_the_old_program() {
        let mut bases = vec![b'C'; 398];
        bases.extend_from_slice(b"GTACGGAC");
        let sites = vec![site(399, "G", "GCCA", 0.3), site(400, "TACGGA", "T", 0.3)];
        let out = records(&bases, sites.clone(), 1, &[&[0, 1], &[]]);
        assert_eq!(
            out,
            [(
                400,
                "TACGGA".into(),
                "CCAT".into(),
                vec!["1".into(), "0".into()]
            )]
        );
        // Si las dos están en copias distintas solo son adyacentes.
        let out = records(&bases, sites, 1, &[&[0], &[1]]);
        assert_eq!(out.len(), 2, "{out:?}");
        assert_eq!((out[0].0, out[1].0), (399, 400));
    }

    /// Caso límite 18 con el alelo de una copia más ancho que su inserción
    /// (lo suministrado con genotipos por copia): la copia 0 lleva `CGT` con
    /// `AA` detrás (`2 CGT>CGTAA`, cuyo cambio es una inserción al final del
    /// tramo, no en su primera base) y el SNP `5 A>G`, que empieza justo
    /// después: un registro, como con una inserción normalizada. Muere con la
    /// regla anterior, que miraba la clase del sitio y su primera base.
    #[test]
    fn an_insertion_at_the_end_of_a_wider_allele_joins_the_next_record() {
        let sites = vec![
            site(2, "CGT", "C", 0.3),
            site(2, "CGT", "CGTAA", 0.3),
            site(5, "A", "G", 0.3),
        ];
        let out = records(b"ACGTACGTAC", sites, 2, &[&[1, 2], &[0]]);
        assert_eq!(
            out,
            [(3, "GTA".into(), "A,GTAAG".into(), vec!["2|1".into()])]
        );
    }

    /// Caso límite 20: en un registro multialélico, `GT` conserva la fase y
    /// la dosis de cada copia.
    #[test]
    fn genotypes_keep_phase_and_dosage_in_multiallelic_records() {
        let sites = vec![site(3, "G", "A", 0.3), site(3, "G", "T", 0.3)];
        let out = records(b"ACGTA", sites, 2, &[&[0], &[1], &[1], &[], &[1], &[1]]);
        assert_eq!(
            out,
            [(
                3,
                "G".into(),
                "A,T".into(),
                vec!["1|2".into(), "2|0".into(), "2|2".into()]
            )]
        );
    }

    /// Caso límite 21: inserción y deleción en la misma ancla salen en un
    /// registro con los `ALT` en orden de bytes.
    #[test]
    fn insertion_and_deletion_on_one_anchor_have_a_canonical_order() {
        let sites = vec![site(2, "CG", "C", 0.3), site(2, "C", "CTT", 0.3)];
        let out = records(b"ACGTA", sites.clone(), 1, &[&[1], &[0]]);
        assert_eq!(
            out,
            [(
                2,
                "CG".into(),
                "C,CTTG".into(),
                vec!["1".into(), "2".into()]
            )]
        );
        let reversed = records(b"ACGTA", sites, 1, &[&[0], &[1]]);
        assert_eq!(reversed[0].2, "C,CTTG");
    }

    /// Un registro leído: posición base 0, `REF`, `ALT` y `GT` haploides.
    type Parsed = (usize, Vec<u8>, Vec<Vec<u8>>, Vec<usize>);

    /// Caso límite 17: cada sitio aparece una sola vez en la reconstrucción.
    /// Propiedad sobre matrices densas al azar: aplicar los `GT` de los
    /// registros a la referencia reproduce cada copia, los registros no se
    /// pisan, no repiten posición y ya están normalizados.
    #[test]
    fn records_reconstruct_every_copy_exactly() {
        let seed = RootSeed::from_bytes([21; 32]);
        for round in 0..60 {
            let mut rng = seed.stream("vcf-property", &[&round.to_string()]);
            let bases: Vec<u8> = (0..60)
                .map(|_| {
                    b"ACGT"[uniform_below(&mut rng, if round % 3 == 0 { 2 } else { 4 }) as usize]
                })
                .collect();
            let reference = reference_of(&bases);
            let mut sites = Vec::new();
            for _ in 0..25 {
                let pos = uniform_below(&mut rng, 57) as usize;
                let kind = uniform_below(&mut rng, 3);
                let candidate = match kind {
                    0 => {
                        let alt = b"ACGT"[uniform_below(&mut rng, 4) as usize];
                        (alt != bases[pos]).then(|| (vec![bases[pos]], vec![alt]))
                    }
                    1 => {
                        let k = 1 + uniform_below(&mut rng, 3) as usize;
                        (pos + k + 1 < bases.len() && bases[pos] != bases[pos + k])
                            .then(|| (bases[pos..=pos + k].to_vec(), vec![bases[pos]]))
                    }
                    _ => {
                        let mut alt = vec![bases[pos]];
                        alt.push(b"ACGT"[uniform_below(&mut rng, 4) as usize]);
                        (alt[1] != bases[pos]).then_some((vec![bases[pos]], alt))
                    }
                };
                if let Some((r, a)) = candidate
                    && !sites
                        .iter()
                        .any(|s: &Site| s.pos == pos && s.reference == r && s.alternate == a)
                {
                    sites.push(Site {
                        seq: 0,
                        pos,
                        reference: r,
                        alternate: a,
                        frequencies: vec![0.01],
                    });
                }
            }
            let matrix = build(sites, &reference, false).unwrap();
            // Cada copia lleva un sitio al azar de cada locus, o ninguno.
            let copies = 6;
            let columns: Vec<Vec<u8>> = matrix
                .loci
                .iter()
                .map(|locus| {
                    (0..copies)
                        .map(|_| {
                            uniform_below(&mut rng, (locus.last - locus.first + 1) as u64) as u8
                        })
                        .collect()
                })
                .collect();
            let samples: Vec<String> = (0..copies).map(|i| format!("S{i}")).collect();
            let mut writer =
                TruthWriter::new(Vec::new(), &matrix, &[], &reference, &samples, 1).unwrap();
            for (index, column) in columns.iter().enumerate() {
                writer.push_locus(index, column).unwrap();
            }
            let (out, _) = writer.finish().unwrap();
            let text = String::from_utf8(out).unwrap();
            let parsed: Vec<Parsed> = text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|line| {
                    let f: Vec<&str> = line.split('\t').collect();
                    (
                        f[1].parse::<usize>().unwrap() - 1,
                        f[3].as_bytes().to_vec(),
                        f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
                        f[9..].iter().map(|g| g.parse().unwrap()).collect(),
                    )
                })
                .collect();
            for pair in parsed.windows(2) {
                assert!(
                    pair[0].0 + pair[0].1.len() <= pair[1].0,
                    "round {round}: {text}"
                );
            }
            for (pos, reference_allele, alternates, _) in &parsed {
                let mut alleles = vec![reference_allele.clone()];
                alleles.extend(alternates.iter().cloned());
                assert_eq!(normalize(&bases, *pos, alleles.clone()), (*pos, alleles));
            }
            for copy in 0..copies {
                let mut carried: Vec<&Site> = matrix
                    .loci
                    .iter()
                    .zip(&columns)
                    .filter(|(_, column)| column[copy] > 0)
                    .map(|(locus, column)| {
                        &matrix.sites[locus.first + usize::from(column[copy]) - 1]
                    })
                    .collect();
                let truth = apply_sites(&bases, &mut carried).unwrap();
                let mut rebuilt = Vec::new();
                let mut cursor = 0;
                for (pos, reference_allele, alternates, genotypes) in &parsed {
                    rebuilt.extend_from_slice(&bases[cursor..*pos]);
                    match genotypes[copy] {
                        0 => rebuilt.extend_from_slice(reference_allele),
                        g => rebuilt.extend_from_slice(&alternates[g - 1]),
                    }
                    cursor = pos + reference_allele.len();
                }
                rebuilt.extend_from_slice(&bases[cursor..]);
                assert_eq!(rebuilt, truth, "round {round}, copy {copy}: {text}");
            }
        }
    }

    #[test]
    fn normalization_matches_bcftools_on_known_records() {
        let bases = b"GCAAAAT";
        // Deleción sin alinear dentro de una tira: sale anclada antes.
        assert_eq!(
            normalize(bases, 4, vec![b"AA".to_vec(), b"A".to_vec()]),
            (1, vec![b"CA".to_vec(), b"C".to_vec()])
        );
        // Prefijo común: se recorta mientras todos conservan dos bases.
        assert_eq!(
            normalize(bases, 0, vec![b"GCA".to_vec(), b"GTA".to_vec()]),
            (1, vec![b"C".to_vec(), b"T".to_vec()])
        );
        // En la primera base no se puede anteponer nada.
        assert_eq!(
            normalize(b"AAC", 0, vec![b"AA".to_vec(), b"A".to_vec()]),
            (0, vec![b"AA".to_vec(), b"A".to_vec()])
        );
    }

    /// **Lo que pierde con seguridad un alelo del registro escrito**: en
    /// `TTG>TG` nada (la T borrada puede ser cualquiera); en `TTG>T`, la `TG`;
    /// en `TTTATG>G`, también la base de la `POS`; en `CTGCAT>GCAT`, la `CT`;
    /// un alelo que no es deleción pura (`ACGT>AG`), una inserción o un SNP,
    /// nada. Muere si se toma la colocación de más a la izquierda (`TTG>TG`
    /// perdería la `POS`) o la de más a la derecha.
    #[test]
    fn surely_lost_bases_are_those_every_placement_deletes() {
        // `None`: no pierde nada con seguridad.
        for (reference, alternate, expected) in [
            ("TTG", "TG", None),
            ("TTG", "T", Some((1, 3))),
            ("TTTATG", "G", Some((0, 5))),
            ("CTGCAT", "GCAT", Some((0, 2))),
            ("ACCCG", "ACG", Some((2, 3))),
            ("ACGT", "AG", None),
            ("A", "AT", None),
            ("A", "C", None),
        ] {
            let (start, end) = surely_lost(reference.as_bytes(), alternate.as_bytes());
            let lost = (start < end).then_some((start, end));
            assert_eq!(lost, expected, "{reference}>{alternate}");
        }
    }

    /// **Un `*` según el registro escrito, no según el sitio** (hallazgo
    /// grave de la revisión de la entrega 6b). Sobre `G A C T T G C A`, la
    /// copia 0 lleva `3 CT>C` (borra la primera T) y la copia 1 `4 TTG>T`;
    /// se funden y el recorte del prefijo común deja el registro en la 4,
    /// `TTG>T,TG`, donde el alelo de la copia 0 borra una de las dos T sin que
    /// se sepa cuál. La copia 2 inserta tras la 4: su registro estructural va
    /// en la 4, que la copia 0 puede conservar: lleva 0. Antes llevaba `*`,
    /// decidido con la T que borraba el sitio de la matriz.
    #[test]
    fn a_fused_record_trimmed_past_a_structural_anchor_gives_no_star() {
        use crate::structural::{Class, Inserted, Plan, Structural};
        let bases = b"GACTTGCAGGTACCA";
        let reference = reference_of(bases);
        let sites = vec![site(3, "CT", "C", 0.3), site(4, "TTG", "T", 0.3)];
        let matrix = build(sites, &reference, false).unwrap();
        assert_eq!(matrix.loci.len(), 1);
        let insertion = Structural {
            class: Class::Insertion,
            seq: 0,
            anchor: 3,
            length: 50,
            copies: 1,
            inserted: b"A".repeat(50),
            copy: 2,
            inverted: false,
            source: None,
        };
        let plan = Plan::new(vec![insertion], &matrix, &[], &reference);
        let sv_records = plan.records(&reference, &[Inserted::FromReference]);
        let samples = vec!["S0".to_owned(), "S1".to_owned(), "S2".to_owned()];
        let mut writer = TruthWriter::with_structural(
            Vec::new(),
            &matrix,
            &[],
            &reference,
            &samples,
            1,
            Some(&plan),
            sv_records,
        )
        .unwrap();
        writer.push_locus(0, &[1, 2, 0]).unwrap();
        let (out, _) = writer.finish().unwrap();
        let lines: Vec<String> = String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').skip(1).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(lines.len(), 2, "{lines:#?}");
        assert_eq!(lines[0], "4 . TTG T,TG . PASS . GT 2 1 0");
        let fields: Vec<&str> = lines[1].split(' ').collect();
        assert_eq!(fields[0], "4");
        assert!(!fields[3].contains('*'), "{}", lines[1]);
        assert_eq!(&fields[8..], ["0", "0", "1"]);
    }

    /// **Y al revés: `*` donde el registro escrito borra la `POS`** (el otro
    /// sentido del mismo hallazgo, y la deuda «`*` o 0 dentro de una
    /// repetición»). La copia 0 lleva un `4 CC>C` sin normalizar (como puede
    /// traerlo la forma 2) sobre `T C C A`: el sitio borra la 5, pero la verdad
    /// lo escribe `3 TC>T`, que borra la 4. La copia 1 inserta tras la 4: la
    /// copia 0 perdió esa base según el registro y lleva `*`. Antes llevaba 0.
    #[test]
    fn a_star_where_the_written_record_deletes_the_position() {
        use crate::structural::{Class, Inserted, Plan, Structural};
        let bases = b"GATCCAGGTACCAGT";
        let reference = reference_of(bases);
        let matrix = build(vec![site(4, "CC", "C", 0.3)], &reference, false).unwrap();
        let insertion = Structural {
            class: Class::Insertion,
            seq: 0,
            anchor: 3,
            length: 50,
            copies: 1,
            inserted: b"A".repeat(50),
            copy: 1,
            inverted: false,
            source: None,
        };
        let plan = Plan::new(vec![insertion], &matrix, &[], &reference);
        let sv_records = plan.records(&reference, &[Inserted::FromReference]);
        let samples = vec!["S0".to_owned(), "S1".to_owned()];
        let mut writer = TruthWriter::with_structural(
            Vec::new(),
            &matrix,
            &[],
            &reference,
            &samples,
            1,
            Some(&plan),
            sv_records,
        )
        .unwrap();
        writer.push_locus(0, &[1, 0]).unwrap();
        let (out, _) = writer.finish().unwrap();
        let lines: Vec<String> = String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').skip(1).collect::<Vec<_>>().join(" "))
            .collect();
        assert_eq!(lines[0], "3 . TC T . PASS . GT 1 0");
        let fields: Vec<&str> = lines[1].split(' ').collect();
        assert_eq!(fields[0], "4");
        assert!(fields[3].ends_with(",*"), "{}", lines[1]);
        assert_eq!(&fields[8..], ["2", "1"]);
    }

    /// **La red de los estructurales** (hallazgo grave de la revisión de la
    /// versión 0.5.0): si un registro pequeño que lleva una copia pisa la
    /// huella de un estructural suyo que no lo anuló, la escritura se detiene
    /// en vez de escribir una verdad que `consensus` no rehace. Para
    /// llegar ahí sin el defecto del envoltorio, el plan se prepara sobre una
    /// matriz vacía (no anula nada) y el escritor recibe otra. La inserción
    /// de la copia 1 está anclada en la base 3 (base 0): su deleción `TC>T`
    /// en la 2 la pisa y se detiene; un SNP en el ancla (`C>A` en la 3) es lo
    /// único que admite su huella, y se escribe; la misma deleción en la
    /// copia 0, sin estructural, también. Muere sin la comprobación y si
    /// admite en el ancla algo que no es un SNP.
    #[test]
    fn the_writer_stops_when_a_copy_record_touches_its_own_structural() {
        use crate::structural::{Class, Inserted, Plan, Structural};
        let bases = b"GATCCAGGTACCAGT";
        let reference = reference_of(bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let insertion = Structural {
            class: Class::Insertion,
            seq: 0,
            anchor: 3,
            length: 50,
            copies: 1,
            inserted: b"A".repeat(50),
            copy: 1,
            inverted: false,
            source: None,
        };
        let plan = Plan::new(vec![insertion], &empty, &[], &reference);
        let samples = vec!["S0".to_owned(), "S1".to_owned()];
        let write = |site: Site, column: &[u8]| {
            let matrix = build(vec![site], &reference, false).unwrap();
            let mut writer = TruthWriter::with_structural(
                Vec::new(),
                &matrix,
                &[],
                &reference,
                &samples,
                1,
                Some(&plan),
                plan.records(&reference, &[Inserted::FromReference]),
            )
            .unwrap();
            writer.push_locus(0, column)?;
            writer.finish().map(|(out, _)| {
                String::from_utf8(out)
                    .unwrap()
                    .lines()
                    .filter(|line| !line.starts_with('#'))
                    .count()
            })
        };
        let error = write(site(4, "CC", "C", 0.3), &[0, 1]).unwrap_err();
        assert!(
            error.contains("la copia 1 de S1") && error.contains("estructural INS anclado en"),
            "{error}"
        );
        assert_eq!(write(site(4, "CC", "C", 0.3), &[1, 0]), Ok(2));
        assert_eq!(write(site(4, "C", "A", 0.3), &[0, 1]), Ok(2));
        let error = write(site(4, "C", "CT", 0.3), &[0, 1]).unwrap_err();
        assert!(error.contains("la copia 1 de S1"), "{error}");
    }

    /// **La red, con huellas que empiezan antes del registro** (verificación
    /// de la raíz de la revisión de la versión 0.5.0: buscar las zonas solo
    /// desde el inicio del registro sobrevivía a todas las pruebas, y es el
    /// caso más corriente). Sobre `GATCCAGGTACCAGT`, la copia 1 lleva una
    /// deleción anclada en la base 1 (base 0) que borra 2..=11, y la copia 0
    /// una duplicación en tándem con el mismo cuerpo, que conserva lo de
    /// 2..=10. Un SNP en la 6 detiene la escritura en la copia 1 (cae en lo
    /// borrado) y se escribe en la copia 0 (dentro de lo que conserva); un
    /// SNP en la 11, la última base del cuerpo, la detiene en la copia 0. Las
    /// dos zonas empiezan en la 1, antes de cada registro. Muere si las
    /// zonas se buscan desde el inicio del registro y no desde el inicio
    /// menos la zona más larga.
    #[test]
    fn the_writer_guard_sees_structurals_that_start_before_the_record() {
        use crate::structural::{Class, Inserted, Plan, Structural};
        let bases = b"GATCCAGGTACCAGT";
        let reference = reference_of(bases);
        let empty = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let structural = |class: Class, copies: u8, copy: u32| Structural {
            class,
            seq: 0,
            anchor: 1,
            length: 10,
            copies,
            inserted: Vec::new(),
            copy,
            inverted: false,
            source: None,
        };
        let plan = Plan::new(
            vec![
                structural(Class::Deletion, 1, 1),
                structural(Class::TandemDuplication, 2, 0),
            ],
            &empty,
            &[],
            &reference,
        );
        let samples = vec!["S0".to_owned(), "S1".to_owned()];
        let write = |site: Site, column: &[u8]| {
            let matrix = build(vec![site], &reference, false).unwrap();
            let mut writer = TruthWriter::with_structural(
                Vec::new(),
                &matrix,
                &[],
                &reference,
                &samples,
                1,
                Some(&plan),
                plan.records(
                    &reference,
                    &[Inserted::FromReference, Inserted::FromReference],
                ),
            )
            .unwrap();
            writer.push_locus(0, column)?;
            writer.finish().map(|_| ())
        };
        let error = write(site(7, "G", "T", 0.3), &[0, 1]).unwrap_err();
        assert!(
            error.contains("la copia 1 de S1") && error.contains("estructural DEL anclado en"),
            "{error}"
        );
        assert_eq!(write(site(7, "G", "T", 0.3), &[1, 0]), Ok(()));
        let error = write(site(12, "C", "A", 0.3), &[1, 0]).unwrap_err();
        assert!(
            error.contains("la copia 1 de S0") && error.contains("estructural DUP anclado en"),
            "{error}"
        );
    }

    /// **Un microsatélite contraído no da `*`** (F1-VER-04), ni aunque la
    /// contracción sea tan grande que se sepa qué bases borra: la copia 0
    /// lleva el `(CA)×10` de 6..25 (base 1) contraído a una unidad, que borra
    /// con seguridad 8..23, y la copia 1 inserta tras la 16. En el registro de
    /// la inserción la copia 0 lleva 0. Muere si las bases perdidas se toman
    /// también de los registros de microsatélite.
    #[test]
    fn a_contracted_microsatellite_gives_no_star() {
        use crate::detection::Tract;
        use crate::matrix::{Draw, Matrix};
        use crate::microsatellite::Microsatellite;
        use crate::structural::{Class, Inserted, Plan, Structural};
        let mut bases = b"GTAGT".to_vec();
        bases.extend(b"CA".repeat(10));
        bases.extend_from_slice(b"TTGACCGTA");
        let reference = reference_of(&bases);
        let matrix = Matrix {
            sites: Vec::new(),
            loci: Vec::new(),
            dropped_all_zero: 0,
        };
        let repeats = [Microsatellite {
            tract: Tract {
                seq: 0,
                start: 5,
                end: 25,
                motif: b"CA".to_vec(),
            },
            id: "r".to_owned(),
            alleles: vec![bases[5..25].to_vec(), b"CA".to_vec()],
            draw: Draw::Fixed(Vec::new()),
        }];
        let insertion = Structural {
            class: Class::Insertion,
            seq: 0,
            anchor: 15,
            length: 50,
            copies: 1,
            inserted: b"A".repeat(50),
            copy: 1,
            inverted: false,
            source: None,
        };
        let plan = Plan::new(vec![insertion], &matrix, &[], &reference);
        let sv_records = plan.records(&reference, &[Inserted::FromReference]);
        let samples = vec!["S0".to_owned(), "S1".to_owned()];
        let mut writer = TruthWriter::with_structural(
            Vec::new(),
            &matrix,
            &repeats,
            &reference,
            &samples,
            1,
            Some(&plan),
            sv_records,
        )
        .unwrap();
        writer.push_repeat(0, &[1, 0]).unwrap();
        let (out, _) = writer.finish().unwrap();
        let lines: Vec<Vec<String>> = String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').map(str::to_owned).collect())
            .collect();
        assert_eq!(lines.len(), 2, "{lines:#?}");
        assert_eq!((lines[0][1].as_str(), lines[0][4].as_str()), ("5", "TCA"));
        assert_eq!(lines[1][1], "16");
        assert!(!lines[1][4].contains('*'), "{:?}", lines[1]);
        assert_eq!((lines[1][9].as_str(), lines[1][10].as_str()), ("0", "1"));
    }

    /// **Búsqueda adversarial del escritor de la verdad con la forma 2**
    /// (caso límite 105; F1-SNV-07, decisión del responsable del
    /// 14/11/2026). Cada caso, de semilla fija:
    ///
    /// - una referencia de 16 a 40 bases hecha de tiradas de homopolímeros y
    ///   de dinucleótidos (donde un *indel* tiene varias colocaciones);
    /// - de dos a cuatro individuos diploides;
    /// - en algunas copias, de uno a cuatro cambios **sin normalizar** de la
    ///   forma 2: *indels* desplazados a la derecha dentro de su tirada y SNP
    ///   con bases de contexto sin recortar; en otras, cambios normalizados
    ///   (como la forma 3), delante y detrás.
    ///
    /// Lo fijado se reúne con [`crate::supplied::build_fixed`] (los casos que
    /// rechaza no cuentan) y se escribe dos veces: con la retención de la
    /// forma 2 ([`TruthWriter::hold_unnormalized`]) y sin ella. Con ella,
    /// nunca un error, los registros no se pisan, cada uno está normalizado y
    /// aplicar los `GT` a la referencia reproduce cada copia. Sin ella, si no
    /// hay error, los bytes son **los mismos** (retener no cambia lo que ya
    /// se escribía); y los casos en que sin ella sale «defecto interno» se
    /// cuentan **dentro** de la búsqueda, como prueba de que llega a la
    /// situación que la retención arregla.
    #[derive(Debug, Default)]
    struct SearchStats {
        cases: u64,
        accepted: u64,
        /// Cambios de la forma 2 sin normalizar en los casos aceptados.
        unnormalized: u64,
        /// Copias con dos o más cambios sin normalizar en loci distintos.
        split_copies: u64,
        /// Casos en que el escritor sin retención se detiene con «defecto
        /// interno».
        needed_hold: u64,
        /// Casos en que la combinación de los cambios de una copia lleva el
        /// tramo de algún locus más a la izquierda que alinear cada sitio por
        /// separado (revisión de la versión 0.5.0).
        combined: u64,
    }

    /// Un registro leído: posición base 0, `REF`, `ALT` y `GT` como texto.
    type ParsedDiploid = (usize, Vec<u8>, Vec<Vec<u8>>, Vec<String>);

    /// Un cambio generado: `(posición base 0, REF, ALT, sin normalizar)`.
    type Change = (usize, Vec<u8>, Vec<u8>, bool);

    fn search_reference(rng: &mut impl crate::rng::WordSource) -> Vec<u8> {
        let mut bases = Vec::new();
        let length = 16 + uniform_below(rng, 25) as usize;
        while bases.len() < length {
            let first = b"ACGT"[uniform_below(rng, 4) as usize];
            match uniform_below(rng, 3) {
                0 => bases.extend(std::iter::repeat_n(
                    first,
                    2 + uniform_below(rng, 4) as usize,
                )),
                1 => {
                    let mut second = b"ACGT"[uniform_below(rng, 4) as usize];
                    if second == first {
                        second = if first == b'A' { b'C' } else { b'A' };
                    }
                    for _ in 0..2 + uniform_below(rng, 3) {
                        bases.extend_from_slice(&[first, second]);
                    }
                }
                _ => bases.push(first),
            }
        }
        bases
    }

    /// Un cambio al azar: SNP, deleción o inserción, normalizado (alineado a
    /// la izquierda y recortado) o, con `shift`, desplazado a la derecha
    /// todo lo que admita su tirada o con contexto sin recortar. Devuelve
    /// también el ancla que tendría normalizado.
    fn search_change(
        rng: &mut impl crate::rng::WordSource,
        bases: &[u8],
        shift: bool,
    ) -> Option<(Change, usize)> {
        let n = bases.len();
        match uniform_below(rng, 3) {
            0 => {
                let p = uniform_below(rng, n as u64) as usize;
                // La mitad de las veces, la base de un vecino: alarga o une
                // tiradas, que es donde los cambios se combinan.
                let alt = match uniform_below(rng, 4) {
                    0 if p + 1 < n => bases[p + 1],
                    1 if p > 0 => bases[p - 1],
                    _ => b"ACGT"[uniform_below(rng, 4) as usize],
                };
                if alt == bases[p] {
                    return None;
                }
                let pad = if shift {
                    uniform_below(rng, 3) as usize
                } else {
                    0
                };
                let end = (p + 1 + pad).min(n);
                let mut alternate = vec![alt];
                alternate.extend_from_slice(&bases[p + 1..end]);
                Some(((p, bases[p..end].to_vec(), alternate, end > p + 1), p))
            }
            1 => {
                let k = 1 + uniform_below(rng, 3) as usize;
                if n < k + 2 {
                    return None;
                }
                let mut a = uniform_below(rng, (n - k - 1) as u64) as usize;
                // Alineada a la izquierda...
                while a > 0 && bases[a] == bases[a + k] {
                    a -= 1;
                }
                // ...y, con `shift`, a la derecha tanto como admita la tirada.
                let normal = a;
                if shift {
                    while a + k + 1 < n && bases[a + 1] == bases[a + k + 1] {
                        a += 1;
                    }
                }
                Some((
                    (a, bases[a..=a + k].to_vec(), vec![bases[a]], a != normal),
                    normal,
                ))
            }
            _ => {
                let mut a = uniform_below(rng, n as u64) as usize;
                let mut inserted: Vec<u8> = (0..1 + uniform_below(rng, 3))
                    .map(|_| b"ACGT"[uniform_below(rng, 4) as usize])
                    .collect();
                while a > 0 && bases[a] == *inserted.last().expect("not empty") {
                    inserted.rotate_right(1);
                    inserted[0] = bases[a];
                    a -= 1;
                }
                let normal = a;
                if shift {
                    while a + 1 < n && bases[a + 1] == inserted[0] {
                        inserted.rotate_left(1);
                        *inserted.last_mut().expect("not empty") = bases[a + 1];
                        a += 1;
                    }
                }
                let mut alternate = vec![bases[a]];
                alternate.extend_from_slice(&inserted);
                Some(((a, vec![bases[a]], alternate, a != normal), normal))
            }
        }
    }

    /// Un SNP en el borde de la tirada de un *indel* cuya ancla normalizada
    /// es `normal`: en el ancla, con la base de la tirada, o en la primera
    /// base de la tirada, con la del ancla. Junto al *indel* desplazado, la
    /// copia puede alinearse más a la izquierda que los dos (las
    /// reproducciones del caso límite 105 son así).
    fn boundary_snp(
        rng: &mut impl crate::rng::WordSource,
        bases: &[u8],
        normal: usize,
    ) -> Option<Change> {
        if normal + 1 >= bases.len() {
            return None;
        }
        let (at, alt) = if uniform_below(rng, 2) == 0 {
            (normal, bases[normal + 1])
        } else {
            (normal + 1, bases[normal])
        };
        (alt != bases[at]).then(|| (at, vec![bases[at]], vec![alt], false))
    }

    /// El texto de la verdad, o el error del escritor.
    fn write_search_truth(
        matrix: &Matrix,
        reference: &Reference,
        samples: &[String],
        held: Option<&[Option<usize>]>,
    ) -> Result<String, String> {
        let mut writer =
            TruthWriter::new(Vec::new(), matrix, &[], reference, samples, 2).expect("header");
        if let Some(held) = held {
            writer.hold_unnormalized(held);
        }
        for (index, locus) in matrix.loci.iter().enumerate() {
            let crate::matrix::Draw::Fixed(row) = &locus.draw else {
                unreachable!("only fixed loci");
            };
            writer.push_locus(index, row)?;
        }
        let (out, _) = writer.finish()?;
        Ok(String::from_utf8(out).expect("UTF-8"))
    }

    fn search_case(case: u64, stats: &mut SearchStats) {
        use crate::supplied::{FixedAllele, Origin, build_fixed};
        stats.cases += 1;
        let seed = RootSeed::from_bytes([105; 32]);
        let mut rng = seed.stream("writer-search", &[&case.to_string()]);
        let bases = search_reference(&mut rng);
        let reference = reference_of(&bases);
        let individuals = 2 + uniform_below(&mut rng, 3) as usize;
        let copies = individuals * 2;
        let names: Vec<String> = (0..individuals).map(|i| format!("S{i}")).collect();
        let mut alleles = Vec::new();
        let mut per_copy: Vec<Vec<Change>> = vec![Vec::new(); copies];
        for (copy, changes) in per_copy.iter_mut().enumerate() {
            // Uno de cada dos: cambios sin normalizar; si no, normalizados o
            // ninguno.
            let (shift, count) = match uniform_below(&mut rng, 4) {
                0 | 1 => (true, 1 + uniform_below(&mut rng, 4)),
                2 => (false, 1 + uniform_below(&mut rng, 2)),
                _ => (false, 0),
            };
            for _ in 0..count {
                let Some((change, normal)) = search_change(&mut rng, &bases, shift) else {
                    continue;
                };
                let companion = if shift && change.3 && change.1.len() != change.2.len() {
                    if uniform_below(&mut rng, 2) == 0 {
                        boundary_snp(&mut rng, &bases, normal)
                    } else {
                        None
                    }
                } else {
                    None
                };
                for change in std::iter::once(change).chain(companion) {
                    alleles.push(FixedAllele {
                        site: Site {
                            seq: 0,
                            pos: change.0,
                            reference: change.1.clone(),
                            alternate: change.2.clone(),
                            frequencies: Vec::new(),
                        },
                        carriers: vec![copy as u32],
                        origin: Origin {
                            source: usize::from(!shift),
                            line: alleles.len() + 1,
                        },
                    });
                    changes.push(change);
                }
            }
        }
        let sources = ["forma 2".to_owned(), "forma 3".to_owned()];
        let Ok((matrix, _)) = build_fixed(alleles.clone(), &reference, &names, 2, &sources) else {
            return;
        };
        stats.accepted += 1;
        // Lo que retiene el escritor: la posición del último cambio
        // suministrado (formas 2 y 3), como en `run.rs`.
        let held: Vec<Option<usize>> = vec![alleles.iter().map(|allele| allele.site.pos).max()];
        let locus_of = |pos: usize| {
            matrix
                .loci
                .iter()
                .position(|locus| {
                    let site = &matrix.sites[locus.first];
                    site.pos <= pos && pos < site.end()
                })
                .expect("every change is in a locus")
        };
        for changes in &per_copy {
            let unnormalized: Vec<usize> = changes
                .iter()
                .filter(|change| change.3)
                .map(|change| locus_of(change.0))
                .collect();
            stats.unnormalized += unnormalized.len() as u64;
            let mut distinct = unnormalized.clone();
            distinct.sort_unstable();
            distinct.dedup();
            if distinct.len() >= 2 {
                stats.split_copies += 1;
            }
        }
        let describe = || {
            format!(
                "case {case}: {} {per_copy:?}",
                String::from_utf8_lossy(&bases)
            )
        };
        let per_site = matrix.loci.iter().map(|locus| {
            matrix.sites[locus.first..locus.last]
                .iter()
                .map(|site| {
                    normalize(
                        &bases,
                        site.pos,
                        vec![site.reference.clone(), site.alternate.clone()],
                    )
                    .0
                })
                .chain(std::iter::once(matrix.sites[locus.first].pos))
                .min()
                .expect("a locus has sites")
        });
        if crate::structural::locus_spans(&matrix, &reference)
            .iter()
            .zip(per_site)
            .any(|((_, start, _), alone)| *start < alone)
        {
            stats.combined += 1;
        }
        let text = write_search_truth(&matrix, &reference, &names, Some(&held))
            .unwrap_or_else(|error| panic!("{error}; {}", describe()));
        match write_search_truth(&matrix, &reference, &names, None) {
            Ok(unheld) => assert_eq!(unheld, text, "holding changed bytes; {}", describe()),
            Err(error) if error.starts_with("defecto interno") => stats.needed_hold += 1,
            Err(error) => panic!("{error}; {}", describe()),
        }
        let parsed: Vec<ParsedDiploid> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|line| {
                let f: Vec<&str> = line.split('\t').collect();
                (
                    f[1].parse::<usize>().unwrap() - 1,
                    f[3].as_bytes().to_vec(),
                    f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
                    f[9..].iter().map(|g| (*g).to_owned()).collect(),
                )
            })
            .collect();
        for pair in parsed.windows(2) {
            assert!(
                pair[0].0 + pair[0].1.len() <= pair[1].0,
                "overlap; {}",
                describe()
            );
        }
        for (pos, reference_allele, alternates, _) in &parsed {
            let mut all = vec![reference_allele.clone()];
            all.extend(alternates.iter().cloned());
            assert_eq!(
                normalize(&bases, *pos, all.clone()),
                (*pos, all),
                "{}",
                describe()
            );
        }
        for (copy, changes) in per_copy.iter().enumerate() {
            let mut edits: Vec<(usize, usize, Vec<u8>)> = changes
                .iter()
                .map(|(pos, r, a, _)| {
                    let site = Site {
                        seq: 0,
                        pos: *pos,
                        reference: r.clone(),
                        alternate: a.clone(),
                        frequencies: Vec::new(),
                    };
                    let (start, end, new) = site.edit();
                    (start, end, new.to_vec())
                })
                .collect();
            edits.sort_by_key(|(start, end, _)| (*start, *end));
            let mut expected = Vec::new();
            let mut cursor = 0;
            for (start, end, new) in &edits {
                expected.extend_from_slice(&bases[cursor..*start]);
                expected.extend_from_slice(new);
                cursor = *end;
            }
            expected.extend_from_slice(&bases[cursor..]);
            let mut rebuilt = Vec::new();
            let mut cursor = 0;
            for (pos, reference_allele, alternates, genotypes) in &parsed {
                rebuilt.extend_from_slice(&bases[cursor..*pos]);
                let gt: usize = genotypes[copy / 2]
                    .split('|')
                    .nth(copy % 2)
                    .unwrap()
                    .parse()
                    .unwrap();
                match gt {
                    0 => rebuilt.extend_from_slice(reference_allele),
                    g => rebuilt.extend_from_slice(&alternates[g - 1]),
                }
                cursor = pos + reference_allele.len();
            }
            rebuilt.extend_from_slice(&bases[cursor..]);
            assert_eq!(rebuilt, expected, "copy {copy}; {}", describe());
        }
    }

    /// La búsqueda corta, para la integración continua: 20 000 casos. Exige
    /// que genere de verdad lo que busca (contado dentro de la búsqueda):
    /// cambios sin normalizar, copias con dos o más en loci distintos y casos
    /// en que el escritor sin retención se detenía.
    #[test]
    fn the_writer_holds_unnormalized_supplied_changes_in_a_search() {
        let mut stats = SearchStats::default();
        for case in 0..20_000 {
            search_case(case, &mut stats);
        }
        println!("{stats:?}");
        // Medido el 14/11/2026: 9994 aceptados, 25 219 cambios sin
        // normalizar, 6072 copias con dos o más en loci distintos y 114 casos
        // que sin retención se detenían. Desde la revisión de la versión
        // 0.5.0 el tramo de cada locus empieza también donde empieza la
        // combinación de los cambios de una copia
        // ([`crate::structural::locus_spans`]), y el suelo del escritor sin
        // retención ya los ve casi todos: queda uno (el caso 10800, un locus
        // que llega y se funde con un registro pendiente cuyo tramo ya no
        // cuenta en el suelo). La retención sigue haciendo falta; los casos
        // en que la combinación mueve un tramo se cuentan aparte (medido:
        // 2036).
        assert!(stats.accepted >= 8000, "{stats:?}");
        assert!(stats.unnormalized >= 20_000, "{stats:?}");
        assert!(stats.split_copies >= 5000, "{stats:?}");
        assert!(stats.needed_hold >= 1, "{stats:?}");
        assert!(stats.combined >= 1000, "{stats:?}");
    }

    /// La pasada larga, fuera de la integración continua:
    /// `GPS_WRITER_SEARCH_CASES=1000000 cargo test --release --lib
    /// long_writer_search -- --ignored --nocapture`.
    #[test]
    #[ignore = "pasada larga; se ejecuta a mano"]
    fn long_writer_search() {
        let cases: u64 = std::env::var("GPS_WRITER_SEARCH_CASES")
            .ok()
            .and_then(|text| text.parse().ok())
            .unwrap_or(100_000);
        let mut stats = SearchStats::default();
        for case in 0..cases {
            search_case(case, &mut stats);
        }
        println!("{stats:?}");
        assert!(stats.needed_hold > 0, "{stats:?}");
    }

    /// **Búsqueda adversarial del escritor con microsatélites** (caso límite
    /// 114; hallazgo de la revisión de la entrega 9). Como
    /// [`search_case`], con tractos de microsatélite en las tiradas de la
    /// referencia (homopolímeros de 4 bases o más y dinucleótidos de 3
    /// unidades o más, algunos pegados) que llevan alelos de más o menos
    /// unidades por copia, junto a cambios de la forma 2 (desplazados, con
    /// contexto) y de la forma 3 (normalizados, que [`build_fixed`] reescribe
    /// sobre el tramo del locus compuesto). Como en el programa, un tracto
    /// que toca el cambio de algún sitio se retira (aquí no se absorbe). Los
    /// registros de microsatélite no se normalizan y, fundidos con un sitio,
    /// empiezan donde empieza su grupo en bruto: es lo que hacía pisar un
    /// registro ya escrito. Cada caso: ningún error, los registros no se
    /// pisan, los que no llevan microsatélite están normalizados y aplicar
    /// los `GT` reproduce cada copia.
    ///
    /// [`build_fixed`]: crate::supplied::build_fixed
    #[derive(Debug, Default)]
    struct RepeatSearchStats {
        cases: u64,
        accepted: u64,
        /// Casos aceptados con algún microsatélite que lleva alguna copia.
        with_repeats: u64,
        /// Registros con un microsatélite y algo más (otro microsatélite o un
        /// sitio): los que empiezan en el inicio en bruto de su grupo.
        fused_repeat_records: u64,
        /// De ellos, los que empiezan antes del ancla de su primer tracto.
        fused_left_of_anchor: u64,
        /// Casos en que el escritor sin el alcance de los pendientes se
        /// detiene con «defecto interno»: los que el arreglo corrige.
        needed_reach: u64,
    }

    /// Los tractos de `bases`: tiradas de una base de 4 o más y de dos bases
    /// de 3 unidades o más, que no se solapan (pueden ir pegadas) y empiezan
    /// en la base 1 o después (tienen ancla); cada una se queda con
    /// probabilidad 3/4.
    fn search_tracts(
        rng: &mut impl crate::rng::WordSource,
        bases: &[u8],
    ) -> Vec<crate::detection::Tract> {
        let mut tracts = Vec::new();
        let mut at = 1;
        while at < bases.len() {
            let mut run = 1;
            while at + run < bases.len() && bases[at + run] == bases[at] {
                run += 1;
            }
            let mut pair = 0;
            if at + 1 < bases.len() && bases[at + 1] != bases[at] {
                pair = 2;
                while at + pair < bases.len() && bases[at + pair] == bases[at + pair - 2] {
                    pair += 1;
                }
                pair -= pair % 2;
            }
            let (length, motif) = if run >= 4 {
                (run, vec![bases[at]])
            } else if pair >= 6 {
                (pair, bases[at..at + 2].to_vec())
            } else {
                at += 1;
                continue;
            };
            if uniform_below(rng, 4) > 0 {
                tracts.push(crate::detection::Tract {
                    seq: 0,
                    start: at,
                    end: at + length,
                    motif,
                });
            }
            // El siguiente puede empezar justo detrás: pegados, con su ancla
            // en la última base de este.
            at += length;
        }
        tracts
    }

    /// Si el cambio de `site` toca `tract` (la regla de los microsatélites:
    /// una inserción en sus bordes o dentro, o un cambio que comparte una de
    /// sus bases).
    fn touches(site: &Site, tract: &crate::detection::Tract) -> bool {
        let (start, end, _) = site.edit();
        if start == end {
            (tract.start..=tract.end).contains(&start)
        } else {
            start < tract.end && end > tract.start
        }
    }

    /// Un cambio pegado al final de un tracto de `tracts`, donde se funde con
    /// su microsatélite: un SNP en la base siguiente o la de después, con
    /// `shift` (forma 2) y una a tres bases de contexto delante que entran en
    /// el tracto (como `24 TCT>TCC`); o una deleción anclada en la última
    /// base del tracto, normalizada (como `7 TC>T`).
    fn near_tract_change(
        rng: &mut impl crate::rng::WordSource,
        bases: &[u8],
        tracts: &[crate::detection::Tract],
        shift: bool,
    ) -> Option<Change> {
        let tract = &tracts[uniform_below(rng, tracts.len() as u64) as usize];
        let n = bases.len();
        if uniform_below(rng, 2) == 0 {
            let p = tract.end + uniform_below(rng, 2) as usize;
            if p >= n {
                return None;
            }
            let alt = b"ACGT"[uniform_below(rng, 4) as usize];
            if alt == bases[p] {
                return None;
            }
            let pad = if shift {
                (1 + uniform_below(rng, 3) as usize).min(p)
            } else {
                0
            };
            let mut alternate = bases[p - pad..p].to_vec();
            alternate.push(alt);
            Some((p - pad, bases[p - pad..=p].to_vec(), alternate, pad > 0))
        } else {
            let a = tract.end - 1;
            let k = 1 + uniform_below(rng, 3) as usize;
            (a + k < n && bases[a] != bases[a + k])
                .then(|| (a, bases[a..=a + k].to_vec(), vec![bases[a]], false))
        }
    }

    fn search_repeat_case(case: u64, stats: &mut RepeatSearchStats) {
        use crate::matrix::Draw;
        use crate::microsatellite::Microsatellite;
        use crate::supplied::{FixedAllele, Origin, build_fixed};
        stats.cases += 1;
        let seed = RootSeed::from_bytes([114; 32]);
        let mut rng = seed.stream("writer-repeat-search", &[&case.to_string()]);
        let bases = search_reference(&mut rng);
        let reference = reference_of(&bases);
        let tracts = search_tracts(&mut rng, &bases);
        let individuals = 2 + uniform_below(&mut rng, 2) as usize;
        let copies = individuals * 2;
        let names: Vec<String> = (0..individuals).map(|i| format!("S{i}")).collect();
        let mut alleles = Vec::new();
        let mut per_copy: Vec<Vec<Change>> = vec![Vec::new(); copies];
        for (copy, changes) in per_copy.iter_mut().enumerate() {
            let (shift, count) = match uniform_below(&mut rng, 3) {
                0 => (true, 1 + uniform_below(&mut rng, 3)),
                1 => (false, 1 + uniform_below(&mut rng, 3)),
                _ => (false, 0),
            };
            for _ in 0..count {
                if !tracts.is_empty() && uniform_below(&mut rng, 2) == 0 {
                    if let Some(change) = near_tract_change(&mut rng, &bases, &tracts, shift) {
                        alleles.push(FixedAllele {
                            site: Site {
                                seq: 0,
                                pos: change.0,
                                reference: change.1.clone(),
                                alternate: change.2.clone(),
                                frequencies: Vec::new(),
                            },
                            carriers: vec![copy as u32],
                            origin: Origin {
                                source: usize::from(!shift),
                                line: alleles.len() + 1,
                            },
                        });
                        changes.push(change);
                    }
                    continue;
                }
                let Some((change, normal)) = search_change(&mut rng, &bases, shift) else {
                    continue;
                };
                let companion = if shift && change.3 && uniform_below(&mut rng, 2) == 0 {
                    boundary_snp(&mut rng, &bases, normal)
                } else {
                    None
                };
                for change in std::iter::once(change).chain(companion) {
                    alleles.push(FixedAllele {
                        site: Site {
                            seq: 0,
                            pos: change.0,
                            reference: change.1.clone(),
                            alternate: change.2.clone(),
                            frequencies: Vec::new(),
                        },
                        carriers: vec![copy as u32],
                        origin: Origin {
                            source: usize::from(!shift),
                            line: alleles.len() + 1,
                        },
                    });
                    changes.push(change);
                }
            }
        }
        let sources = ["forma 2".to_owned(), "forma 3".to_owned()];
        let Ok((matrix, _)) = build_fixed(alleles.clone(), &reference, &names, 2, &sources) else {
            return;
        };
        stats.accepted += 1;
        // Lo que toca un sitio de la matriz se retira, como en el programa.
        let tracts: Vec<crate::detection::Tract> = tracts
            .into_iter()
            .filter(|tract| !matrix.sites.iter().any(|site| touches(site, tract)))
            .collect();
        let repeats: Vec<Microsatellite> = tracts
            .iter()
            .map(|tract| {
                let units = tract.len() / tract.motif.len();
                let mut alleles = vec![bases[tract.start..tract.end].to_vec()];
                for delta in [-2_i64, -1, 1, 2] {
                    let n = units as i64 + delta;
                    if n >= 1 {
                        alleles.push(tract.motif.repeat(n as usize));
                    }
                }
                Microsatellite {
                    tract: tract.clone(),
                    id: String::new(),
                    alleles,
                    draw: Draw::Fixed(Vec::new()),
                }
            })
            .collect();
        let columns: Vec<Vec<u8>> = repeats
            .iter()
            .map(|repeat| {
                (0..copies)
                    .map(|_| {
                        if uniform_below(&mut rng, 2) == 0 {
                            0
                        } else {
                            uniform_below(&mut rng, repeat.alleles.len() as u64) as u8
                        }
                    })
                    .collect()
            })
            .collect();
        if columns.iter().flatten().any(|allele| *allele > 0) {
            stats.with_repeats += 1;
        }
        let held: Vec<Option<usize>> = vec![alleles.iter().map(|allele| allele.site.pos).max()];
        // El orden de `run.rs`: por inicio de registro, el locus antes que el
        // microsatélite.
        let mut items: Vec<((usize, u8), usize)> = matrix
            .loci
            .iter()
            .enumerate()
            .map(|(index, locus)| ((matrix.sites[locus.first].pos, 0), index))
            .chain(
                repeats
                    .iter()
                    .enumerate()
                    .map(|(index, repeat)| ((repeat.record_start(), 1), index)),
            )
            .collect();
        items.sort_unstable();
        let describe = || {
            format!(
                "case {case}: {} {per_copy:?} tracts {:?} columns {columns:?}",
                String::from_utf8_lossy(&bases),
                tracts.iter().map(|t| (t.start, t.end)).collect::<Vec<_>>()
            )
        };
        let write = |without_reach: bool| -> Result<String, String> {
            let mut writer = TruthWriter::new(Vec::new(), &matrix, &repeats, &reference, &names, 2)
                .expect("header");
            writer.without_reach = without_reach;
            writer.hold_unnormalized(&held);
            for ((_, kind), index) in &items {
                if *kind == 0 {
                    let Draw::Fixed(row) = &matrix.loci[*index].draw else {
                        unreachable!("only fixed loci");
                    };
                    writer.push_locus(*index, row)?;
                } else {
                    writer.push_repeat(*index, &columns[*index])?;
                }
            }
            let (out, _) = writer.finish()?;
            Ok(String::from_utf8(out).expect("UTF-8"))
        };
        let text = write(false).unwrap_or_else(|error| panic!("{error}; {}", describe()));
        match write(true) {
            Ok(unreached) => assert_eq!(unreached, text, "the reach changed bytes; {}", describe()),
            Err(error) if error.starts_with("defecto interno") => stats.needed_reach += 1,
            Err(error) => panic!("{error}; {}", describe()),
        }
        let parsed: Vec<(ParsedDiploid, bool)> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|line| {
                let f: Vec<&str> = line.split('\t').collect();
                (
                    (
                        f[1].parse::<usize>().unwrap() - 1,
                        f[3].as_bytes().to_vec(),
                        f[4].split(',').map(|a| a.as_bytes().to_vec()).collect(),
                        f[9..].iter().map(|g| (*g).to_owned()).collect(),
                    ),
                    f[7].starts_with("RN="),
                )
            })
            .collect();
        for pair in parsed.windows(2) {
            assert!(
                pair[0].0.0 + pair[0].0.1.len() <= pair[1].0.0,
                "overlap; {}",
                describe()
            );
        }
        for ((pos, reference_allele, alternates, _), repeat) in &parsed {
            if *repeat {
                let alone = tracts
                    .iter()
                    .any(|t| t.start == pos + 1 && t.end == pos + reference_allele.len());
                if !alone {
                    stats.fused_repeat_records += 1;
                    if !tracts.iter().any(|t| t.start == pos + 1) {
                        stats.fused_left_of_anchor += 1;
                    }
                }
                continue;
            }
            let mut all = vec![reference_allele.clone()];
            all.extend(alternates.iter().cloned());
            assert_eq!(
                normalize(&bases, *pos, all.clone()),
                (*pos, all),
                "{}",
                describe()
            );
        }
        for copy in 0..copies {
            // El haplotipo de la copia: los sitios de la matriz que lleva (su
            // alelo combinado en cada locus, como lo construye el programa)
            // y el alelo de cada microsatélite.
            let mut edits: Vec<(usize, usize, Vec<u8>)> = matrix
                .loci
                .iter()
                .filter_map(|locus| {
                    let Draw::Fixed(row) = &locus.draw else {
                        unreachable!("only fixed loci");
                    };
                    (row[copy] > 0).then(|| {
                        let (start, end, new) =
                            matrix.sites[locus.first + usize::from(row[copy]) - 1].edit();
                        (start, end, new.to_vec())
                    })
                })
                .collect();
            for (repeat, column) in repeats.iter().zip(&columns) {
                if column[copy] > 0 {
                    edits.push((
                        repeat.tract.start,
                        repeat.tract.end,
                        repeat.alleles[usize::from(column[copy])].clone(),
                    ));
                }
            }
            edits.sort_by_key(|(start, end, _)| (*start, *end));
            let mut expected = Vec::new();
            let mut cursor = 0;
            for (start, end, new) in &edits {
                expected.extend_from_slice(&bases[cursor..*start]);
                expected.extend_from_slice(new);
                cursor = *end;
            }
            expected.extend_from_slice(&bases[cursor..]);
            let mut rebuilt = Vec::new();
            let mut cursor = 0;
            for ((pos, reference_allele, alternates, genotypes), _) in &parsed {
                rebuilt.extend_from_slice(&bases[cursor..*pos]);
                let gt: usize = genotypes[copy / 2]
                    .split('|')
                    .nth(copy % 2)
                    .unwrap()
                    .parse()
                    .unwrap();
                match gt {
                    0 => rebuilt.extend_from_slice(reference_allele),
                    g => rebuilt.extend_from_slice(&alternates[g - 1]),
                }
                cursor = pos + reference_allele.len();
            }
            rebuilt.extend_from_slice(&bases[cursor..]);
            assert_eq!(rebuilt, expected, "copy {copy}; {}", describe());
        }
    }

    /// La búsqueda corta con microsatélites, para la integración continua:
    /// 20 000 casos. Exige que genere lo que busca, contado dentro: casos con
    /// microsatélites, registros de microsatélite fundidos, los que empiezan
    /// antes del ancla de su tracto y los casos que sin el alcance de los
    /// pendientes se detenían (con él, los demás dan los mismos bytes).
    #[test]
    fn the_writer_never_overwrites_a_record_when_a_repeat_fuses_a_site() {
        let mut stats = RepeatSearchStats::default();
        for case in 0..20_000 {
            search_repeat_case(case, &mut stats);
        }
        println!("{stats:?}");
        // Medido el 14/11/2026, con la forma 3 retenida como la 2: 12 932
        // aceptados, 8790 con microsatélites, 4658 registros de microsatélite
        // fundidos (406 antes de su ancla) y 22 casos que sin el alcance de
        // los pendientes se detenían.
        assert!(stats.accepted >= 11_000, "{stats:?}");
        assert!(stats.with_repeats >= 7500, "{stats:?}");
        assert!(stats.fused_repeat_records >= 4000, "{stats:?}");
        assert!(stats.fused_left_of_anchor >= 300, "{stats:?}");
        assert!(stats.needed_reach >= 15, "{stats:?}");
    }

    /// La pasada larga con microsatélites, fuera de la integración continua:
    /// `GPS_WRITER_SEARCH_CASES=1000000 cargo test --release --lib
    /// long_writer_repeat_search -- --ignored --nocapture`.
    #[test]
    #[ignore = "pasada larga; se ejecuta a mano"]
    fn long_writer_repeat_search() {
        let cases: u64 = std::env::var("GPS_WRITER_SEARCH_CASES")
            .ok()
            .and_then(|text| text.parse().ok())
            .unwrap_or(100_000);
        let mut stats = RepeatSearchStats::default();
        for case in 0..cases {
            search_repeat_case(case, &mut stats);
        }
        println!("{stats:?}");
        assert!(stats.needed_reach > 0, "{stats:?}");
    }
}
