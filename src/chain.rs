//! **Correspondencia haplotipo → referencia en formato chain de UCSC**
//! (F1-VER-09, entrega 10).
//!
//! Cada haplotipo (copia y secuencia) se describe con varias cadenas: la
//! **principal**, en hebra `+` sobre su misma secuencia, con todo lo que
//! sigue en su sitio; una por **inversión**, en hebra `-` sobre su cuerpo; y
//! una por cada **repetición añadida** de una duplicación, sobre su cuerpo o
//! su origen, en `+` o en `-` si es invertida. Lo **nuevo** (lo insertado) no
//! está en ningún bloque. Los cambios de base no cortan los bloques.
//!
//! **Alineamiento de los cambios pequeños** ([`align_change`]): a la
//! izquierda, como `bcftools norm`. Se alinea el tramo que va del final del
//! cambio anterior de la copia al final del cambio con lo que lo sustituye:
//! se recorta el sufijo común más largo y después el prefijo común; si lo que
//! queda es un *indel* puro, recortar primero el sufijo lo deja en su
//! posición más a la izquierda sin pasar del cambio anterior; si queda un
//! cambio complejo, el hueco va al principio de lo que queda y el resto se
//! alinea base a base.
//!
//! Coordenadas internas en base 0 y semiabiertas; en el fichero, las de UCSC
//! (en hebra `-`, las de la consulta cuentan sobre la complementaria inversa).

use std::fmt::Write as _;
use std::io::{self, Write};

use crate::individual::Edit;

/// Un paso del alineamiento de un tramo de la referencia con el de un
/// haplotipo: bases alineadas (iguales o no), borradas en el haplotipo o
/// nuevas en él.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Match(usize),
    Deleted(usize),
    Inserted(usize),
}

/// **El alineamiento de un cambio pequeño** (F1-VER-09): `reference` es el
/// tramo de la referencia desde el final del cambio anterior de la copia
/// hasta el final del cambio, y `alternate`, lo que queda en el haplotipo.
/// Recorta el sufijo común más largo y después el prefijo común más largo;
/// lo que queda: base a base si mide lo mismo; un hueco si un lado queda
/// vacío (y entonces está en su posición más a la izquierda); y, si los dos
/// tienen bases y distinta longitud, el hueco al principio y el resto base a
/// base.
pub fn align_change(reference: &[u8], alternate: &[u8], out: &mut Vec<Op>) {
    let suffix = reference
        .iter()
        .rev()
        .zip(alternate.iter().rev())
        .take_while(|(r, a)| r == a)
        .count();
    let (reference_rest, alternate_rest) = (
        &reference[..reference.len() - suffix],
        &alternate[..alternate.len() - suffix],
    );
    let prefix = reference_rest
        .iter()
        .zip(alternate_rest)
        .take_while(|(r, a)| r == a)
        .count();
    let (removed, added) = (reference_rest.len() - prefix, alternate_rest.len() - prefix);
    out.push(Op::Match(prefix));
    match removed.cmp(&added) {
        std::cmp::Ordering::Equal => out.push(Op::Match(removed)),
        std::cmp::Ordering::Greater => {
            out.push(Op::Deleted(removed - added));
            out.push(Op::Match(added));
        }
        std::cmp::Ordering::Less => {
            out.push(Op::Inserted(added - removed));
            out.push(Op::Match(removed));
        }
    }
    out.push(Op::Match(suffix));
}

/// Un bloque alineado: las bases `t..t+len` del haplotipo con `q..q+len` de
/// la referencia (hebra directa). En una cadena de hebra contraria, la base
/// `t + i` va con la `q + len − 1 − i`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Block {
    pub t: usize,
    pub q: usize,
    pub len: usize,
}

/// Una cadena: su secuencia de la referencia, su hebra y sus bloques en
/// orden del haplotipo.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Chain {
    pub q_seq: usize,
    pub reverse: bool,
    pub blocks: Vec<Block>,
}

impl Chain {
    fn new(q_seq: usize, reverse: bool) -> Self {
        Self {
            q_seq,
            reverse,
            blocks: Vec::new(),
        }
    }

    /// Alinea `len` bases del haplotipo desde `t` con la referencia desde
    /// `q`, en hebra directa, juntándolas con el bloque anterior si sigue.
    fn aligned(&mut self, t: usize, q: usize, len: usize) {
        if len == 0 {
            return;
        }
        if let Some(last) = self.blocks.last_mut()
            && last.t + last.len == t
            && last.q + last.len == q
        {
            last.len += len;
            return;
        }
        self.blocks.push(Block { t, q, len });
    }

    /// Las cadenas de lo que viene de otro sitio, base a base: `mapped[i]` es
    /// la base de la referencia de la base `t + i` del haplotipo, o `None` si
    /// es nueva. Un bloque es una tirada de bases con posiciones seguidas
    /// (crecientes en hebra directa, decrecientes en la contraria).
    fn from_bases(q_seq: usize, reverse: bool, t: usize, mapped: &[Option<usize>]) -> Self {
        let mut chain = Self::new(q_seq, reverse);
        let mut index = 0;
        while index < mapped.len() {
            let Some(first) = mapped[index] else {
                index += 1;
                continue;
            };
            let mut len = 1;
            while let Some(Some(next)) = mapped.get(index + len) {
                let expected = if reverse {
                    first.checked_sub(len)
                } else {
                    Some(first + len)
                };
                if Some(*next) != expected {
                    break;
                }
                len += 1;
            }
            let q = if reverse { first + 1 - len } else { first };
            chain.blocks.push(Block {
                t: t + index,
                q,
                len,
            });
            index += len;
        }
        chain
    }
}

/// De dónde vienen las bases que pone un estructural, en orden: una pieza
/// por cadena (la inversión, cada repetición añadida de una duplicación).
/// Lo que no cubre ninguna pieza es nuevo.
#[derive(Clone, Debug, Default)]
pub struct StructuralMap {
    pub pieces: Vec<Piece>,
}

/// Una pieza de lo que pone un estructural: `mapped[i]` es la base de la
/// referencia (secuencia `q_seq`) de su base `i`, o `None` si es nueva.
#[derive(Clone, Debug)]
pub struct Piece {
    pub q_seq: usize,
    pub reverse: bool,
    pub mapped: Vec<Option<usize>>,
}

/// Las cadenas de un haplotipo: la principal y las demás.
#[derive(Clone, Debug, Default)]
pub struct HaplotypeChains {
    pub main: Chain,
    pub others: Vec<Chain>,
}

/// Si un cambio deja su tramo como la referencia: el alelo de un
/// microsatélite que la copia lleva igual que la referencia, que se aplica
/// como cambio pero no lo es. No cuenta como «el cambio anterior de la
/// copia», que frena el hueco del siguiente (F1-VER-09): si contara, en un
/// compuesto como `(AAG)n(G)n`, cuya segunda tirada empieza en la última
/// base de la primera, una `G` menos no podría correrse a esa base, como
/// hace `bcftools norm` (hallazgo medio de la revisión de la entrega 10).
fn is_unchanged(bases: &[u8], edit: &Edit<'_>) -> bool {
    edit.structural.is_none() && edit.bases == &bases[edit.start..edit.end]
}

/// Base a base, de dónde viene cada base de `bases[from..to]` con los
/// cambios pequeños `edits` (ordenados, todos dentro): la posición en la
/// referencia, o `None` si es nueva. Es lo que se copia en una repetición
/// añadida: su cuerpo (o su origen) con los cambios de su copia.
#[must_use]
pub fn mapped_bases(
    bases: &[u8],
    from: usize,
    to: usize,
    edits: &[Edit<'_>],
) -> Vec<Option<usize>> {
    let mut mapped = Vec::with_capacity(to - from + 16);
    let mut ops = Vec::new();
    let mut alternate = Vec::new();
    let mut cursor = from;
    for edit in edits {
        if is_unchanged(bases, edit) {
            continue;
        }
        ops.clear();
        alternate.clear();
        alternate.extend_from_slice(&bases[cursor..edit.start]);
        alternate.extend_from_slice(edit.bases);
        align_change(&bases[cursor..edit.end], &alternate, &mut ops);
        for op in &ops {
            match *op {
                Op::Match(n) => {
                    mapped.extend((cursor..cursor + n).map(Some));
                    cursor += n;
                }
                Op::Deleted(n) => cursor += n,
                Op::Inserted(n) => mapped.extend(std::iter::repeat_n(None, n)),
            }
        }
        debug_assert_eq!(cursor, edit.end);
    }
    mapped.extend((cursor..to).map(Some));
    mapped
}

/// **Las cadenas de un haplotipo** (F1-VER-09): `bases` es su secuencia de
/// la referencia (`seq`), `edits` sus cambios ya ordenados por
/// [`crate::individual::apply_edits`] y `structural(i)`, de dónde vienen las
/// bases del estructural `i` (el índice de [`Edit::structural`]).
pub fn haplotype_chains<'m>(
    seq: usize,
    bases: &[u8],
    edits: &[Edit<'_>],
    structural: impl Fn(u32) -> &'m StructuralMap,
) -> HaplotypeChains {
    let mut main = Chain::new(seq, false);
    let mut others = Vec::new();
    let (mut t, mut cursor) = (0, 0);
    let mut ops = Vec::new();
    let mut alternate = Vec::new();
    for edit in edits {
        if is_unchanged(bases, edit) {
            continue;
        }
        match edit.structural {
            Some(index) => {
                // Lo de delante, igual que la referencia.
                main.aligned(t, cursor, edit.start - cursor);
                t += edit.start - cursor;
                let mut offset = t;
                for piece in &structural(index).pieces {
                    let chain =
                        Chain::from_bases(piece.q_seq, piece.reverse, offset, &piece.mapped);
                    if !chain.blocks.is_empty() {
                        others.push(chain);
                    }
                    offset += piece.mapped.len();
                }
                t += edit.bases.len();
            }
            None => {
                ops.clear();
                alternate.clear();
                alternate.extend_from_slice(&bases[cursor..edit.start]);
                alternate.extend_from_slice(edit.bases);
                align_change(&bases[cursor..edit.end], &alternate, &mut ops);
                let mut q = cursor;
                for op in &ops {
                    match *op {
                        Op::Match(n) => {
                            main.aligned(t, q, n);
                            t += n;
                            q += n;
                        }
                        Op::Deleted(n) => q += n,
                        Op::Inserted(n) => t += n,
                    }
                }
                debug_assert_eq!(q, edit.end);
            }
        }
        cursor = edit.end;
    }
    main.aligned(t, cursor, bases.len() - cursor);
    others.sort_by_key(|chain| chain.blocks.first().map_or(0, |block| block.t));
    HaplotypeChains { main, others }
}

/// Escribe en formato chain las cadenas de un haplotipo llamado `name`, de
/// `size` bases; `reference` da el nombre y la longitud de cada secuencia de
/// la referencia. `id` es el identificador de la siguiente cadena del
/// fichero, que avanza. La puntuación es el número de bases alineadas.
pub fn write_chains(
    out: &mut impl Write,
    name: &str,
    size: usize,
    reference: &[(&str, usize)],
    chains: &HaplotypeChains,
    id: &mut u64,
) -> io::Result<()> {
    let mut text = String::new();
    for chain in std::iter::once(&chains.main).chain(&chains.others) {
        let (Some(first), Some(last)) = (chain.blocks.first(), chain.blocks.last()) else {
            continue;
        };
        let (q_name, q_size) = reference[chain.q_seq];
        // La posición de un bloque en la consulta, en su hebra.
        let q_of = |block: &Block| {
            if chain.reverse {
                q_size - (block.q + block.len)
            } else {
                block.q
            }
        };
        let score: usize = chain.blocks.iter().map(|block| block.len).sum();
        text.clear();
        writeln!(
            text,
            "chain {score} {name} {size} + {} {} {q_name} {q_size} {} {} {} {id}",
            first.t,
            last.t + last.len,
            if chain.reverse { '-' } else { '+' },
            q_of(first),
            q_of(last) + last.len,
        )
        .expect("writing to a String");
        for pair in chain.blocks.windows(2) {
            let (block, next) = (&pair[0], &pair[1]);
            writeln!(
                text,
                "{} {} {}",
                block.len,
                next.t - (block.t + block.len),
                q_of(next) - (q_of(block) + block.len)
            )
            .expect("writing to a String");
        }
        writeln!(text, "{}\n", last.len).expect("writing to a String");
        out.write_all(text.as_bytes())?;
        *id += 1;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ops(reference: &[u8], alternate: &[u8]) -> Vec<Op> {
        let mut out = Vec::new();
        align_change(reference, alternate, &mut out);
        // Sin pasos vacíos y con los alineados seguidos juntos.
        let mut merged: Vec<Op> = Vec::new();
        for op in out {
            match (merged.last_mut(), op) {
                (_, Op::Match(0) | Op::Deleted(0) | Op::Inserted(0)) => {}
                (Some(Op::Match(last)), Op::Match(n)) => *last += n,
                _ => merged.push(op),
            }
        }
        merged
    }

    /// Caso límite 121: un *indel* en una tirada va a su posición más a la
    /// izquierda dentro del tramo, que empieza en el final del cambio
    /// anterior. `GAAAAT` sin una `A` (el `4 AA>A` sin normalizar de la forma
    /// 2): el hueco es la segunda base. Con una `A` de más, la inserción va
    /// detrás de la `G`. Un cambio anterior en la primera `A` (el tramo
    /// empieza después de él) lo frena.
    #[test]
    fn an_indel_in_a_run_goes_to_its_leftmost_place() {
        assert_eq!(
            ops(b"GAAAA", b"GAAA"),
            [Op::Match(1), Op::Deleted(1), Op::Match(3)]
        );
        assert_eq!(
            ops(b"GAAAA", b"GAAAAA"),
            [Op::Match(1), Op::Inserted(1), Op::Match(4)]
        );
        assert_eq!(ops(b"AAA", b"AA"), [Op::Deleted(1), Op::Match(2)]);
    }

    /// Caso límite 121, microsatélite: `T`, el ancla `A` y el tracto
    /// `(CA)×4`, con una unidad menos: como el ancla sigue la tirada, el hueco
    /// empieza en el ancla (`AC` borrado), como lo deja `bcftools norm`; con
    /// una de más, la inserción `AC` va detrás de la `T`.
    #[test]
    fn a_repeat_unit_goes_to_the_start_of_its_run_and_into_the_anchor() {
        assert_eq!(
            ops(b"TACACACACA", b"TACACACA"),
            [Op::Match(1), Op::Deleted(2), Op::Match(7)]
        );
        assert_eq!(
            ops(b"TACACACACA", b"TACACACACACA"),
            [Op::Match(1), Op::Inserted(2), Op::Match(9)]
        );
    }

    /// Un cambio complejo deja el hueco al principio de lo que queda y el
    /// resto base a base; un SNP es un bloque, sin hueco.
    #[test]
    fn a_complex_change_puts_its_gap_first() {
        assert_eq!(
            ops(b"GACGTT", b"GTTT"),
            [Op::Match(1), Op::Deleted(2), Op::Match(3)]
        );
        assert_eq!(
            ops(b"GACT", b"GTTGCT"),
            [Op::Match(1), Op::Inserted(2), Op::Match(3)]
        );
        assert_eq!(ops(b"GACT", b"GTCT"), [Op::Match(4)]);
    }

    fn small(start: usize, end: usize, bases: &[u8], repeat: Option<u32>) -> Edit<'_> {
        Edit {
            start,
            end,
            bases,
            repeat,
            structural: None,
        }
    }

    /// Caso límite 121, el freno: en `GAAAAT`, la copia lleva un SNP en la
    /// primera `A` y borra una `A` de la tirada. El tramo que se alinea
    /// empieza en el final del SNP, así que el hueco va a la segunda `A` (la
    /// primera tras el SNP), no a la primera: el SNP queda alineado con su
    /// base de la referencia. Muere si el tramo empieza antes del cambio
    /// anterior de la copia.
    #[test]
    fn the_previous_change_of_the_copy_stops_the_gap() {
        let bases = b"GAAAAT";
        let edits = [small(1, 2, b"C", None), small(4, 5, b"", None)];
        let chains = haplotype_chains(0, bases, &edits, |_| unreachable!());
        assert_eq!(
            chains.main.blocks,
            [Block { t: 0, q: 0, len: 2 }, Block { t: 2, q: 3, len: 3 }]
        );
        assert!(chains.others.is_empty());
    }

    /// Caso límite 121, microsatélite: `T`, el ancla `A` y el tracto
    /// `(CA)×4` sustituido por `(CA)×3`. El tramo que se alinea empieza en el
    /// final del cambio anterior (aquí, el principio de la secuencia), no en
    /// el del tracto, así que el hueco empieza en el ancla, como lo deja
    /// `bcftools norm`. Muere si el alineamiento de un microsatélite no sale
    /// de su tracto.
    #[test]
    fn a_repeat_allele_aligns_into_its_anchor() {
        let bases = b"TACACACACAG";
        let edits = [small(2, 10, b"CACACA", Some(0))];
        let chains = haplotype_chains(0, bases, &edits, |_| unreachable!());
        assert_eq!(
            chains.main.blocks,
            [Block { t: 0, q: 0, len: 1 }, Block { t: 1, q: 3, len: 8 }]
        );
    }

    /// Lo copiado por una duplicación (hallazgo de la verificación de la
    /// entrega 10): el cuerpo `T (AAG)×2 G×3 C`, con el primer tracto como la
    /// referencia (un cambio que no cambia nada) y una `G` menos en el
    /// segundo. En la repetición añadida, el hueco va a la última `G` del
    /// `(AAG)`, como en la cadena principal y como lo pone `bcftools norm`:
    /// el alelo de referencia del primer tracto no lo frena. Muere si
    /// [`mapped_bases`] no salta los cambios que no cambian nada.
    #[test]
    fn a_copied_body_does_not_stop_the_gap_at_an_unchanged_repeat() {
        let bases = b"TAAGAAGGGGC";
        let edits = [
            small(1, 7, b"AAGAAG", Some(0)),
            small(7, 10, b"GG", Some(1)),
        ];
        let mapped = mapped_bases(bases, 0, bases.len(), &edits);
        let expected: Vec<Option<usize>> = [0, 1, 2, 3, 4, 5, 7, 8, 9, 10]
            .into_iter()
            .map(Some)
            .collect();
        assert_eq!(mapped, expected);
    }

    /// Las bases que vienen de otro sitio forman bloques mientras sus
    /// posiciones siguen, en las dos hebras; lo nuevo los corta.
    #[test]
    fn mapped_bases_make_blocks_in_both_strands() {
        let forward = Chain::from_bases(0, false, 10, &[Some(5), Some(6), None, Some(7), Some(9)]);
        assert_eq!(
            forward.blocks,
            [
                Block {
                    t: 10,
                    q: 5,
                    len: 2
                },
                Block {
                    t: 13,
                    q: 7,
                    len: 1
                },
                Block {
                    t: 14,
                    q: 9,
                    len: 1
                }
            ]
        );
        let reverse = Chain::from_bases(0, true, 0, &[Some(9), Some(8), Some(7), None, Some(5)]);
        assert_eq!(
            reverse.blocks,
            [Block { t: 0, q: 7, len: 3 }, Block { t: 4, q: 5, len: 1 }]
        );
    }

    /// El texto de una cadena de hebra contraria: las posiciones de la
    /// consulta cuentan sobre la complementaria inversa (caso límite 119).
    #[test]
    fn a_reverse_chain_counts_the_query_on_the_reverse_complement() {
        let chains = HaplotypeChains {
            main: Chain {
                q_seq: 0,
                reverse: false,
                blocks: vec![
                    Block {
                        t: 0,
                        q: 0,
                        len: 10,
                    },
                    Block {
                        t: 20,
                        q: 20,
                        len: 80,
                    },
                ],
            },
            others: vec![Chain {
                q_seq: 0,
                reverse: true,
                blocks: vec![Block {
                    t: 10,
                    q: 10,
                    len: 10,
                }],
            }],
        };
        let mut out = Vec::new();
        let mut id = 1;
        write_chains(&mut out, "I#1#s", 100, &[("s", 100)], &chains, &mut id).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "chain 90 I#1#s 100 + 0 100 s 100 + 0 100 1\n10 10 10\n80\n\n\
             chain 10 I#1#s 100 + 10 20 s 100 - 80 90 2\n10\n\n"
        );
        assert_eq!(id, 3);
    }
}
