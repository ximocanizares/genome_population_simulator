//! **Línea base de la ampliación de *indels* poblacionales**: huella de cambios
//! involuntarios en cinco escenarios que el trabajo de esa ampliación toca de
//! cerca y que ninguna huella anterior cubría.
//!
//! # Qué protege, dicho sin rodeos
//!
//! La ampliación (plan `design/plan-implementacion-indels-poblacionales-0.1.md`,
//! paso F2.2.13, sección 5) cambia el analizador de la matriz poblacional, la
//! agrupación de sus filas en loci, el sorteo de genotipos, la verdad, el VCF y
//! la frontera entre la matriz y los microsatélites. Un escenario **sin
//! *indels* de matriz** —ni filas *indel* en la matriz, ni generador de
//! *indels*, ni sitios *indel* en F5— y sin filas suministradas dentro de un
//! microsatélite tiene que publicar los mismos bytes que antes. Este fichero
//! congela, como literales, el SHA-256 de **todos los ficheros publicados** por
//! cinco escenarios:
//!
//! 5. **Matriz suministrada con un locus bialélico, uno multialélico, uno
//!    activo que sale todo referencia y uno nulo en todas las poblaciones**,
//!    con VCF comprimido e índice, documento general v2 (configuración efectiva
//!    y manifiesto v4) y ploidía 4.
//! 6. **Matriz generada en modo estocástico, con `F` diploide y regiones
//!    ponderadas**: recuento Poisson, un espectro de frecuencias suministrado con
//!    un componente fijo y dos intervalos (logarítmico y lineal) en una
//!    población y el perfil humano incorporado en la otra; referencia simulada.
//! 7. **Detección de microsatélites con matriz generada (solo SNV)**: regiones
//!    ponderadas que rodean los tractos plantados, de modo que la exclusión del
//!    catálogo en el generador decide de verdad qué bases se pueden elegir.
//! 8. **Detección con un SNV suministrado dentro de un tracto detectado**, que
//!    hasta la entrega 3 del plan **retiraba** ese tracto y desde entonces es
//!    **un alelo más** del microsatélite (recongelado el 03/11/2026, ver
//!    abajo).
//! 9. **Matriz reutilizada** (añadido el 03/11/2026 a petición de la revisión
//!    adversarial de la entrega 0): una primera ejecución prepara un par con un
//!    locus multialélico normalizado y la ejecución congelada lo reutiliza.
//!
//! Los números siguen los de la sección 5 del plan; los escenarios 1 a 4 de esa
//! sección ya existían (`tests/repeat_detection_frozen_identity.rs`,
//! `tests/repeat_scale_frozen_identity.rs`, `tests/f5_publication.rs` y
//! `tests/pcr_frozen_identity.rs`).
//!
//! # El escenario 8 cambió a propósito el 03/11/2026
//!
//! Hasta la entrega 3 del plan congelaba la regla provisional de
//! REQ-CONF-143: el SNV suministrado dentro del tracto lo retiraba. **Desde la
//! entrega 3 (pasos F2.2.25 y F2.2.26) ese SNV es un alelo más del
//! microsatélite** (REQ-IND-70, DTF-066, decisión del responsable del
//! 28/10/2026 que sustituyó DP-IND-13, y DP-IND-16 a 20 del 03/11/2026), y la
//! huella se **recongeló** ese día con el binario del árbol de trabajo de la
//! entrega. Lo que se movió, comprobado a mano en los ficheros publicados:
//!
//! - `repeat_catalog.tsv` vuelve a tener el `(CA)10` de 801–820, que ya no se
//!   retira;
//! - `repeat_catalog.metadata.json` deja `retired_tracts` vacía y gana
//!   `absorbed_variants` —la fila de la 810 en el locus de 801–820, con su
//!   causa— y `absorption_limitations`;
//! - `repeat_alleles.tsv` gana la columna `variant_id` y una fila de origen
//!   `population_snvs` con la secuencia del tracto del FASTA con la 810
//!   cambiada, `.` en sus frecuencias y el identificador de la fila;
//! - la verdad no tiene caso SNP en la 810 (sí en la 2000): sus copias están
//!   en el caso del microsatélite; el VCF publica el alelo absorbido como
//!   `ALT` del registro del microsatélite y ningún registro en la 810;
//! - la efectiva y el manifiesto cambian por las huellas y el catálogo; las
//!   estadísticas de la matriz ya no llevan la fila de la 810.
//!
//! `population_snvs.tsv` y su metadato **no** cambian: la fila absorbida sigue
//! en la matriz tal como se suministró (DP-IND-20). Las demás huellas (5, 6,
//! 7 y 9) no se movieron. El control del escenario comprueba todo lo de
//! arriba con aritmética de la prueba.
//!
//! # Los escenarios 7 y 8 cambiaron a propósito el 04/11/2026
//!
//! **Anclaje siempre** (entrega 3 bis del plan, decisión del responsable de
//! ese día; DTC-064, nota de esa fecha): todo registro de microsatélite del
//! VCF lleva delante la base de la referencia anterior al tracto. Los dos
//! escenarios con microsatélites en el VCF, el 7 y el 8, se **recongelaron** ese
//! día con el binario del árbol de trabajo de la entrega, por esa decisión y
//! por la regla alfa (`v0.2.0-test` no es una publicación; DTC-036, nota del
//! 28/10/2026). Antes se comparó, fichero a fichero y campo a campo, lo que
//! publican con lo que publicaba el binario de `98c66e5` compilado aparte con
//! `git archive` y su propio directorio de compilación. Lo único que se mueve:
//!
//! - el VCF (y su índice): cada registro de repetición gana la base de anclaje
//!   delante en `REF` y en cada `ALT`, con el resto de sus bases igual (siete
//!   registros entre los dos escenarios); en el 7, además, los dos SNV
//!   generados que caen justo en la base anterior a un tracto (la 300 y la
//!   1800; un SNV ahí no toca el tracto y el generador puede elegirla) dejan
//!   de tener registro propio y se funden en el del microsatélite, con su
//!   `ALT` y su caso; ningún otro registro cambia;
//! - la cifra medida de bases de tracto del VCF (DTC-097): en la efectiva,
//!   `repeat_output_budget` (`vcf_tract_bases_bound` y el total); en el
//!   manifiesto, `repeat_loci.tract_output`; y en `repeat_alleles.tsv` la
//!   columna `vcf_tract_bases_bound`, con la huella de la tabla en la efectiva;
//! - en el manifiesto, la huella y el tamaño de los ficheros que cambian.
//!
//! La verdad, la matriz, el catálogo y la referencia no cambian. Los escenarios
//! 5, 6 y 9, sin microsatélites, tampoco: sus huellas no se tocaron.
//!
//! # Qué NO protege
//!
//! **No es una obligación de compatibilidad.** La etiqueta `v0.2.0-test` es una
//! versión alfa y no una publicación (nota del 28/10/2026 de DTC-036): los
//! formatos se retocan en su versión actual. Si un cambio **decidido** mueve
//! estos bytes, se actualizan los literales **tras decidirlo por escrito**, no
//! para que la prueba calle.
//!
//! # De dónde salen los literales, y por qué no es circular
//!
//! Se obtuvieron el 3 de noviembre de 2026 (el escenario 9, ese mismo día tras la
//! revisión) ejecutando **este mismo fichero**
//! contra un árbol aparte extraído con `git archive db96283` (el commit que
//! cerró el plan de detección, base de la ampliación), con su propio directorio
//! de compilación y su propio binario. No se calcularon con el árbol de
//! trabajo. Los cinco escenarios ejecutan el binario `run`, no la biblioteca.
//!
//! # Qué discrimina, comprobado el 3 de noviembre de 2026
//!
//! Sobre una copia extraída con `git archive 7ca5416` (que solo difiere de
//! `db96283` en el plan), fuera de git, con su propio directorio de compilación
//! y la copia de seguridad del fichero mutado fuera de la copia. SHA-256 del
//! fichero antes → mutado; restaurado, vuelve al de antes en los cuatro casos:
//!
//! - **Invertir el orden por posición de las filas de la matriz**, en la
//!   preparación de la suministrada y en la de la generada
//!   (`src/population_snvs.rs`, `56836c09…4c57` → `b341a5d2…ce77`): mueren
//!   **los cinco** escenarios, los cinco en la comparación de huellas. En el
//!   9 solo muere porque su matriz tiene tres loci en la misma secuencia: con
//!   un locus por secuencia, como en su primera versión, la inversión no
//!   cambiaba nada y el escenario sobrevivía.
//! - **Ignorar el coeficiente `F`** en el sorteo diploide (`src/randomness.rs`,
//!   `604bc958…2cbb` → `1bb24fcd…f7aa`): muere **solo** el escenario 6, el
//!   único con `F`, en la comparación de huellas.
//! - **Quitar la exclusión del catálogo en el generador**
//!   (`src/population_snvs.rs`, `56836c09…4c57` → `c4f9b59f…1a8d`): muere
//!   **solo** el escenario 7, y muere **en su control positivo**: sin la
//!   exclusión, filas generadas caen dentro de los tractos y los retiran.
//! - **Cambiar el texto de la causa de una retirada** (`src/application.rs`,
//!   `cda78b3c…4d22` → `f9632a5e…cf1b`): muere **solo** el escenario 8, el
//!   único con un tracto retirado, en la comparación de huellas. *Desde el
//!   03/11/2026 el escenario 8 ya no retira nada; lo que lo discrimina ahora
//!   está en el informe de la entrega 3 (tabla de mutaciones).*
//! - **Cambiar el modo que publica una matriz reutilizada** de `reuse` a
//!   `reused` (`src/execution.rs`, `7625cb11…43eb` → `f30ab86d…c96d`): muere
//!   **solo** el escenario 9, y muere porque **la ejecución falla**: el juez de
//!   los recursos publicados rechaza el modo antes de publicar.
//! - **Saltarse la restauración de las frecuencias publicadas** al reutilizar
//!   (`src/population_snvs.rs`, `56836c09…4c57` → `dcb59905…7ef4`): **no muere
//!   ningún escenario**, tampoco el 9. Con este par, aunque su auditoría de
//!   normalización no está vacía, volver a normalizar las frecuencias del TSV
//!   da exactamente las publicadas, de modo que la restauración no cambia nada.
//!   Esta huella **no** vigila esa restauración.
//!
//! Las mutaciones de `F`, de la exclusión y de la causa se repitieron con el
//! escenario 9 ya añadido: siguen matando solo el escenario que se dice.
//!
//! # Qué hacer cuando esta prueba falle
//!
//! El mensaje imprime **la tabla observada completa** del escenario. No se copia
//! sin más: una huella que cambia es o un defecto o una decisión que hay que
//! escribir.
//!
//! # Honestidad sobre el compresor
//!
//! Los `.gz` los comprime `noodles-bgzf`, que puede elegir rutina según el
//! procesador. Por eso cada fichero comprimido lleva **dos** huellas: la del
//! fichero y la de su contenido descomprimido (entrada `#content`). Si solo
//! fallara la primera, el culpable sería el compresor y no el productor. El
//! índice del VCF describe desplazamientos dentro del fichero comprimido y
//! cambia con él.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles_bgzf as bgzf;
use serde_json::Value;
use sha2::{Digest, Sha256};

const SEED: &str = "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f";
static NONCE: AtomicU64 = AtomicU64::new(0);

// ---------------------------------------------------------------------------
// Los literales congelados, obtenidos con el commit `db96283` compilado aparte.
// Cada fila es `(ruta publicada relativa, SHA-256)`.
// ---------------------------------------------------------------------------

const SUPPLIED_MULTIALLELIC_WITH_VCF: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "7d6fbe2c794eda2028e4661b43969f6890d7320e6fffefb3f616f6c00553d7ee",
    ),
    (
        "inputs/config/general.toml",
        "99e67fd1a3330d726518d9fd6195cacde176553a42dee2a3c441991b686e0e37",
    ),
    (
        "manifest.json",
        "10d64842d87531380d8297ee0aee5c124d1b7850dc97227e3089fd072e05806c",
    ),
    (
        "outputs/truth.jsonl",
        "0334bdaa204bfc22b7f81645213c72fb59614a99a7f5fdd8bc543c44e421fc23",
    ),
    (
        "outputs/truth.vcf.gz",
        "077a79f8ac3b3e4dda4664b0e26aee6d29d053f8302cd2b4bc54fe4ed282e791",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "fb05778b8a5eead695fc4df0f30fa124a533f1a2b7de7da0465b1bd746dbc5c4",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "961ed7634125d5e1e1cf9a78207e38970f2312ae6be5fe253e082e60e8078b7b",
    ),
    (
        "population_snvs.metadata.json",
        "3941166b82addc285326a458d5ce02677a683738f3870fc1fbf4f270bf293c02",
    ),
    (
        "population_snvs.tsv",
        "fc1f94b8ab19c54fc247dac7e716d0b0832fa8d5b91848ead400c32819cb7993",
    ),
    (
        "resources/references/ref-main.fa",
        "1dc7783f375c11b5422f1e06513b7e793b358342c19ec879606b325462e665d5",
    ),
];
const GENERATED_STOCHASTIC_WITH_F: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "214cf5ab290262200b8e9271443f3161d894bd48afa8e1077acd930bcfafcd04",
    ),
    (
        "inputs/config/general.toml",
        "febcb4124f6733b108bf9698e13846b4db24debb37a3f88471bbcb6b6839355e",
    ),
    (
        "manifest.json",
        "a9fcd1e3086030c39f975344e6e02db0c4d9860e128af3ef43d9bc4a75bc341e",
    ),
    (
        "outputs/truth.jsonl",
        "4731dd4a45e328abd91f67cf6eee73f17fb85df330e38f51fbfb89203d592741",
    ),
    (
        "outputs/truth.vcf.gz",
        "f8e92e8fb8111bfd384ab44aba2ce7ddcd671ef61a6ff32e25cce36833c19da2",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "f5eaf39021f6826bc30792ecf9432bdb0c19e98c28f7bfef1d56629bb02f3e82",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "b874788cfd11d6905af6cdeaf57d178464c94a5f17fa6f15634dc7d864b3368b",
    ),
    (
        "population_snvs.metadata.json",
        "3bf27a7f9d298bb54c948afbf06c52f147d8339ef5e478e4b0a8849c709f21b3",
    ),
    (
        "population_snvs.tsv",
        "1c20c6348800350b6481e0703989be622c0bdba2221a0a373736509f51d6adf4",
    ),
    (
        "resources/references/ref-main.fa",
        "a5bffe9fca161ec004cc7bce359b7aae2876ab352cb21854430c84d06bf4176b",
    ),
];
const DETECTION_WITH_GENERATED_MATRIX: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "79c7e6284124996692d8a773878c3a0e31d0ebedce5496f88e2a3ea32e5695d8",
    ),
    (
        "inputs/config/general.toml",
        "915897563b6256596141744e38fc3c21318790f321e5ed6936ad9ca870f7ecec",
    ),
    (
        "manifest.json",
        "d02856ef7809921f984f387691659931257ef4b1226e7f5fdf44759f1f65c2fa",
    ),
    (
        "outputs/truth.jsonl",
        "077b0a79995d38be9c34153dd21f7e2b2e74037f0bd863513c605d66f8ebd995",
    ),
    (
        "outputs/truth.vcf.gz",
        "7f95265e46454f12c9aca3b10095eaf2de7acbb9bb85c7f89d015d66cbf9443e",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "ae0cd8e12ec1318a5eeece0fc8f4ab0600acc5fbf76f6e4e008063761388e0ac",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "afb22d2a69297c57675ff184680337f18618a0724a80311136b8c0f2775446ff",
    ),
    (
        "population_snvs.metadata.json",
        "a59945a54c73aff29161df043e4a2aa2dbf83a7a2d16f06ff6a7eba6ee9dc1e1",
    ),
    (
        "population_snvs.tsv",
        "b31141e1a73aa455839943272fa455216c447987f05f8c6ea8c9a0e75c98db9e",
    ),
    (
        "repeat_alleles.tsv",
        "ae05eefced7fd0534f8902967bc92a165a4bbd243dbf9797df10179ebf8a33cb",
    ),
    (
        "repeat_catalog.metadata.json",
        "698f52cdd392187c5480dbf56193145454b432ee416cb0444ece8518aa97d824",
    ),
    (
        "repeat_catalog.tsv",
        "117d997fba054499adebcbf9657b6251fe89ec374764fc99030a0004e7e72633",
    ),
    (
        "resources/references/ref-main.fa",
        "afe0537b04211e80c70684972bd747324e5b0c43c9b75aac5ec990d6061177c1",
    ),
];
const DETECTION_WITH_SUPPLIED_ROW_INSIDE_A_TRACT: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "55fe1e6b5488ab0a33d365506aedebed8c8008ddc3e2045e7a417f6a2c9700e2",
    ),
    (
        "inputs/config/general.toml",
        "572457fa2e4768babf3c911691ff07e23b2fc215aa9d8107f62ae5589cbaf477",
    ),
    (
        "manifest.json",
        "efd2aa4d7f35b7b8cc756daf89184e7f58837df0499886918cdeb28dbb4dee71",
    ),
    (
        "outputs/truth.jsonl",
        "2dfb927ce4d8411e4a4a4defa2a01e9cc9e4d3727e16caaba103b402db60768d",
    ),
    (
        "outputs/truth.vcf.gz",
        "e1f0e1deef190583412cd9d078a8c9462e1df3fc685bc238d4bd69148353ac6d",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "f80b714a7b2256089173bd9b610c0d34c31d99e0eedaf1ea37b5798a620aa62c",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "1016ec904c253724d4cc95ee0b696fa8be3a55b68be0651a4a7c3996d28248bc",
    ),
    (
        "population_snvs.metadata.json",
        "c6fcc785c34a0bebed993e3cbf5da53a479e6c84d085d4b9e4dfb069347b4d71",
    ),
    (
        "population_snvs.tsv",
        "14fb1ffc6c695303cb4871dce365ad927f51e7b2870febd31553c7eced588a55",
    ),
    (
        "repeat_alleles.tsv",
        "68ab8add7285d9f52b61548ae6d1eda08846804eaa4c6cbb8657ee4739a22a50",
    ),
    (
        "repeat_catalog.metadata.json",
        "8f1a4b8a959510ea908eb27a1802616bdeb1c1a60bf7869654284040b63b6c1f",
    ),
    (
        "repeat_catalog.tsv",
        "117d997fba054499adebcbf9657b6251fe89ec374764fc99030a0004e7e72633",
    ),
    (
        "resources/references/ref-main.fa",
        "afe0537b04211e80c70684972bd747324e5b0c43c9b75aac5ec990d6061177c1",
    ),
];

const REUSED_MATRIX: &[(&str, &str)] = &[
    (
        "effective-config.json",
        "ae07cf6e9933c1763d857e866ce11c7937cebf66a0331a31f5ac94ed625a32b2",
    ),
    (
        "inputs/config/general.toml",
        "3cfaab25204a54e86376479a1574aa5bd50f73bff0f204cdfbbd3ac00f2029ce",
    ),
    (
        "manifest.json",
        "58d1ca8277625b9e4b734e7683cfad901cea09004636c0c7d8c8693a0ae1d361",
    ),
    (
        "outputs/truth.jsonl",
        "f4d77533fc9a13940dd7f4e23e175e4113a2dda530c9b7c1d83734f4a2aa649b",
    ),
    (
        "outputs/truth.vcf.gz",
        "8e564ac5f263bbef16f7677a151e9a64062959a2f77f23e961a6571d6933bf4f",
    ),
    (
        "outputs/truth.vcf.gz#content",
        "6940ffa0554e58f00158c1a661b784137fc8e21fd227da342d32e00c20c37022",
    ),
    (
        "outputs/truth.vcf.gz.tbi",
        "a6c0c91852a89507ca1f07d518ac8b1116d40148d05d6e7e22826831c511250a",
    ),
    (
        "resources/references/ref-main.fa",
        "1dc7783f375c11b5422f1e06513b7e793b358342c19ec879606b325462e665d5",
    ),
];

fn temporary() -> PathBuf {
    std::env::temp_dir().join(format!(
        "gps-huella-indels-{}-{}-{}",
        std::process::id(),
        NONCE.fetch_add(1, Ordering::Relaxed),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("reloj")
            .as_nanos()
    ))
}

/// Directorio temporal de un escenario: se borra al soltarse.
struct TemporaryRoot(PathBuf);

impl Drop for TemporaryRoot {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Bases pseudoaleatorias reproducibles (xorshift64), escritas aquí y sin
/// depender del programa.
fn bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[usize::try_from(state >> 62).expect("dos bits")]
        })
        .collect()
}

/// Fondo sin tiradas: ninguna base repite ni la anterior ni la de dos atrás,
/// de modo que el detector solo encuentra lo plantado (y, como mucho, algún
/// tracto de periodo 3 o mayor que el fondo forme por azar).
fn background(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    let mut bases: Vec<u8> = Vec::with_capacity(length);
    while bases.len() < length {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let candidate = b"ACGT"[usize::try_from(state % 4).expect("dos bits")];
        let n = bases.len();
        if (n >= 1 && bases[n - 1] == candidate) || (n >= 2 && bases[n - 2] == candidate) {
            continue;
        }
        bases.push(candidate);
    }
    bases
}

/// Planta `motif × units` desde la base `start` (base uno) y pone en cada
/// flanco una base que no prolonga el tracto. Devuelve `(inicio, fin)` en base
/// uno, cerrado.
fn plant(bases: &mut [u8], start: usize, motif: &str, units: usize) -> (usize, usize) {
    let tract = motif.repeat(units);
    let begin = start - 1;
    let end = begin + tract.len();
    bases[begin..end].copy_from_slice(tract.as_bytes());
    let motif = motif.as_bytes();
    let flank = *b"ACGT"
        .iter()
        .find(|base| **base != motif[0] && **base != motif[motif.len() - 1])
        .expect("una base libre");
    bases[begin - 1] = flank;
    bases[end] = flank;
    (start, end)
}

/// La referencia con microsatélites plantados de los escenarios 7 y 8, y sus
/// tramos `(secuencia, inicio, fin)` en base uno.
type PlantedReference = (
    Vec<(&'static str, Vec<u8>)>,
    Vec<(&'static str, usize, usize)>,
);

fn planted_reference() -> PlantedReference {
    let mut chr1 = background(0x5DEE_CE66_D1CE_4E5B, 3000);
    let mut tracts = Vec::new();
    for (start, motif, units) in [
        (301, "A", 12),
        (801, "CA", 10),
        (1301, "GAT", 7),
        (1801, "AAAG", 6),
    ] {
        let (start, end) = plant(&mut chr1, start, motif, units);
        tracts.push(("chr1", start, end));
    }
    let mut chr2 = background(0x2545_F491_4F6C_DD1D, 2000);
    for (start, motif, units) in [(401, "ACGTT", 5), (1201, "AACGTT", 4)] {
        let (start, end) = plant(&mut chr2, start, motif, units);
        tracts.push(("chr2", start, end));
    }
    (vec![("chr1", chr1), ("chr2", chr2)], tracts)
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn fasta_of(sequences: &[(&str, Vec<u8>)]) -> String {
    let mut text = String::new();
    for (id, bases) in sequences {
        text.push('>');
        text.push_str(id);
        text.push('\n');
        for chunk in bases.chunks(70) {
            text.push_str(std::str::from_utf8(chunk).expect("ASCII"));
            text.push('\n');
        }
    }
    text
}

fn declared_sequences(sequences: &[(&str, Vec<u8>)]) -> String {
    sequences
        .iter()
        .map(|(id, bases)| {
            format!(
                "[[reference.sequences]]\nid = \"{id}\"\nclass = \"chromosome\"\nlength = {}\n\n",
                bases.len()
            )
        })
        .collect()
}

/// La base de referencia de `contig:position`, **leída de la secuencia**.
fn reference_base(sequences: &[(&str, Vec<u8>)], contig: &str, position: usize) -> u8 {
    sequences
        .iter()
        .find(|(id, _)| *id == contig)
        .expect("secuencia")
        .1[position - 1]
}

/// La `rank`-ésima base distinta de la de referencia, en orden A/C/G/T.
fn alternate(reference: u8, rank: usize) -> u8 {
    *b"ACGT"
        .iter()
        .filter(|base| **base != reference)
        .nth(rank)
        .expect("alternativa")
}

/// Una matriz suministrada: cada fila es `(contig, posición, rango del ALT,
/// población, alt_af)`, con `REF` leído de la secuencia.
fn write_matrix(
    path: &Path,
    sequences: &[(&str, Vec<u8>)],
    rows: &[(&str, usize, usize, &str, &str)],
) {
    let mut text = String::from("contig\tposition\tref\talt\tpopulation_id\talt_af\n");
    for (contig, position, rank, population, frequency) in rows {
        let reference = reference_base(sequences, contig, *position);
        text.push_str(&format!(
            "{contig}\t{position}\t{}\t{}\t{population}\t{frequency}\n",
            char::from(reference),
            char::from(alternate(reference, *rank))
        ));
    }
    fs::write(path, text).expect("matriz");
}

const SLIPPAGE: &str = "[reference.repeat_detection]\n\n\
     [reference.repeat_detection.slippage]\nmodel = \"stepwise\"\nmean_events = 1.0\n\n";

const VCF_BGZF: &str = "[vcf_output]\nmode = \"bgzf\"\n\n";

/// Escenario 5: matriz suministrada con un locus bialélico, uno multialélico,
/// uno activo que sale todo referencia y uno nulo en todas las poblaciones;
/// documento general v2, ploidía 4, VCF comprimido.
fn supplied_multiallelic_with_vcf(root: &Path) -> PathBuf {
    let sequences = vec![
        ("chr1", bases(0x9E37_79B9_7F4A_7C15, 1_800)),
        ("chr2", bases(0xD1B5_4A32_D192_ED03, 900)),
    ];
    fs::write(root.join("reference.fa"), fasta_of(&sequences)).expect("FASTA");
    write_matrix(
        &root.join("population-snvs.tsv"),
        &sequences,
        &[
            // Bialélico, con frecuencias distintas por población.
            ("chr1", 200, 0, "P1", "0.4"),
            ("chr1", 200, 0, "P2", "0.6"),
            // Multialélico: dos ALT en la misma posición.
            ("chr1", 700, 0, "P1", "0.3"),
            ("chr1", 700, 0, "P2", "0.2"),
            ("chr1", 700, 2, "P1", "0.25"),
            ("chr1", 700, 2, "P2", "0.5"),
            // Activo, pero con una frecuencia tan baja que todas las copias
            // salen con la referencia: su caso SNP es todo referencia.
            ("chr2", 300, 1, "P1", "0"),
            ("chr2", 300, 1, "P2", "1e-9"),
            // Nulo en todas las poblaciones: se descarta de la vista activa y
            // se registra.
            ("chr2", 600, 0, "P1", "0"),
            ("chr2", 600, 0, "P2", "0"),
        ],
    );
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"2\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             {}\
             [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 2\nploidy = 4\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\"]\n\n\
             [[initial_populations]]\npopulation_id = \"P2\"\nindividual_count = 2\nploidy = 4\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-C\", \"sample-D\"]\n\n\
             {VCF_BGZF}",
            declared_sequences(&sequences)
        ),
    )
    .expect("configuración");
    config
}

/// Escenario 6: matriz generada con recuento Poisson, regiones ponderadas,
/// espectro estocástico suministrado en P1 y perfil humano en P2; `F` diploide
/// en P1; referencia simulada.
fn generated_stochastic_with_f(root: &Path) -> PathBuf {
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"generate\"\n\n[population_snvs.generate]\n\
             count_mode = \"poisson\"\nmean_loci = 25\nspatial_mode = \"weighted_regions\"\n\
             outside_weight = 0.2\nsubstitution_profile = \"uniform_snv12_v1\"\n\n\
             [[population_snvs.generate.regions]]\ncontig = \"chr1\"\nstart = 101\nend = 600\n\
             weight = 3.0\n\n\
             [[population_snvs.generate.regions]]\ncontig = \"chr2\"\nstart = 201\nend = 400\n\
             weight = 1.0\n\n\
             [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
             frequency_model = \"spectrum\"\nfrequency_mode = \"stochastic\"\n\n\
             [[population_snvs.generate.populations.spectrum]]\nkind = \"fixed\"\n\
             fixed_alt_af = 0.0\nweight = 0.1\n\n\
             [[population_snvs.generate.populations.spectrum]]\nkind = \"interval\"\n\
             min_alt_af = 0.01\nmax_alt_af = 0.1\nsampling = \"log_uniform\"\nweight = 0.4\n\n\
             [[population_snvs.generate.populations.spectrum]]\nkind = \"interval\"\n\
             min_alt_af = 0.1\nmax_alt_af = 1.0\nsampling = \"linear_uniform\"\nweight = 0.5\n\n\
             [[population_snvs.generate.populations]]\npopulation_id = \"P2\"\n\
             frequency_model = \"human_1000g_global_sfs_approx_v1\"\n\n\
             [reference]\nkind = \"simulated\"\nid = \"ref-main\"\n\n\
             [reference.composition]\nA = 0.3\nC = 0.2\nG = 0.2\nT = 0.3\n\n\
             [[reference.sequences]]\nid = \"chr1\"\nclass = \"chromosome\"\nlength = 1500\n\n\
             [[reference.sequences]]\nid = \"chr2\"\nclass = \"chromosome\"\nlength = 900\n\n\
             [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 3\nploidy = 2\n\
             genotype_model = \"f_diploid\"\ninbreeding_coefficient = 0.3\n\
             individual_ids = [\"sample-A\", \"sample-B\", \"sample-C\"]\n\n\
             [[initial_populations]]\npopulation_id = \"P2\"\nindividual_count = 2\nploidy = 2\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-D\", \"sample-E\"]\n\n\
             {VCF_BGZF}"
        ),
    )
    .expect("configuración");
    config
}

/// La cabecera común de los escenarios 7 y 8: referencia suministrada con los
/// tractos plantados y la sección de microsatélites.
fn planted_document(root: &Path, matrix: &str) -> PathBuf {
    let (sequences, _) = planted_reference();
    fs::write(root.join("reference.fa"), fasta_of(&sequences)).expect("FASTA");
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             {matrix}\
             [reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
             {SLIPPAGE}{}\
             [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 2\nploidy = 2\n\
             genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\"]\n\n\
             {VCF_BGZF}",
            declared_sequences(&sequences)
        ),
    )
    .expect("configuración");
    config
}

/// Escenario 7: matriz generada cuyas regiones ponderadas rodean cada tracto
/// plantado con diez bases a cada lado, sin peso fuera de ellas. Sin la
/// exclusión del catálogo, buena parte de las filas caería dentro de un tracto.
fn detection_with_generated_matrix(root: &Path) -> PathBuf {
    let (_, tracts) = planted_reference();
    let regions: String = tracts
        .iter()
        .map(|(contig, start, end)| {
            format!(
                "[[population_snvs.generate.regions]]\ncontig = \"{contig}\"\nstart = {}\n\
                 end = {}\nweight = 1.0\n\n",
                start - 10,
                end + 10
            )
        })
        .collect();
    planted_document(
        root,
        &format!(
            "[population_snvs]\nmode = \"generate\"\n\n[population_snvs.generate]\n\
             count_mode = \"exact\"\nlocus_count = 40\nspatial_mode = \"weighted_regions\"\n\
             outside_weight = 0.0\nsubstitution_profile = \"uniform_snv12_v1\"\n\n{regions}\
             [[population_snvs.generate.populations]]\npopulation_id = \"P1\"\n\
             frequency_model = \"uniform\"\nmin_alt_af = 0.2\nmax_alt_af = 0.8\n\n"
        ),
    )
}

/// Escenario 8: una fila suministrada lejos de todo tracto y otra en la base
/// 810, dentro del `(CA)10` de 801–820, que desde la entrega 3 es un alelo
/// más de él (hasta entonces lo retiraba).
fn detection_with_supplied_row_inside_a_tract(root: &Path) -> PathBuf {
    let (sequences, _) = planted_reference();
    write_matrix(
        &root.join("population-snvs.tsv"),
        &sequences,
        &[
            ("chr1", 2000, 0, "P1", "0.5"),
            ("chr1", 810, 0, "P1", "0.5"),
        ],
    );
    planted_document(
        root,
        "[population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n",
    )
}

/// Escenario 9: **matriz reutilizada**. Una primera ejecución prepara una
/// matriz suministrada sobre una referencia suministrada —un locus bialélico y
/// uno multialélico cuya suma en P1 pasa de 1 por 5·10⁻¹⁰, dentro de la
/// tolerancia, de modo que se **normaliza** y la auditoría de normalización no
/// está vacía— y publica el par TSV+JSON en `first/`; el par se copia a
/// `reused/` y la ejecución que se congela lo reutiliza (`mode = "reuse"`) con
/// la misma referencia, dos poblaciones y VCF comprimido. Lo que se congela es
/// el paquete de la **segunda** ejecución, que no vuelve a publicar el par:
/// lo lee por el lector de reutilización. Ese lector restaura además las
/// frecuencias publicadas desde la auditoría, pero con este par la restauración
/// no cambia nada y esta huella **no** la vigila (ver la cabecera).
fn reused_matrix(root: &Path) -> PathBuf {
    let sequences = vec![
        ("chr1", bases(0x9E37_79B9_7F4A_7C15, 1_800)),
        ("chr2", bases(0xD1B5_4A32_D192_ED03, 900)),
    ];
    fs::write(root.join("reference.fa"), fasta_of(&sequences)).expect("FASTA");
    let common = format!(
        "[reference]\nkind = \"supplied\"\nid = \"ref-main\"\nfasta = \"reference.fa\"\n\n\
         {}\
         [[initial_populations]]\npopulation_id = \"P1\"\nindividual_count = 2\nploidy = 2\n\
         genotype_model = \"hwe\"\nindividual_ids = [\"sample-A\", \"sample-B\"]\n\n\
         [[initial_populations]]\npopulation_id = \"P2\"\nindividual_count = 1\nploidy = 2\n\
         genotype_model = \"hwe\"\nindividual_ids = [\"sample-C\"]\n\n",
        declared_sequences(&sequences)
    );
    write_matrix(
        &root.join("population-snvs.tsv"),
        &sequences,
        &[
            // Tres loci en la misma secuencia, para que el orden por posición
            // importe.
            ("chr1", 120, 0, "P1", "0.5"),
            ("chr1", 120, 0, "P2", "0.2"),
            ("chr1", 450, 1, "P1", "0.3"),
            ("chr1", 450, 1, "P2", "0.7"),
            ("chr1", 900, 2, "P1", "0.45"),
            ("chr1", 900, 2, "P2", "0.15"),
            // Suma en P1: 1 + 5e-10, dentro de la tolerancia por omisión de
            // 1e-9: se normaliza y se audita.
            ("chr2", 222, 0, "P1", "0.6"),
            ("chr2", 222, 0, "P2", "0.25"),
            ("chr2", 222, 2, "P1", "0.4000000005"),
            ("chr2", 222, 2, "P2", "0.5"),
        ],
    );
    let first = root.join("prepare.toml");
    fs::write(
        &first,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"supplied\"\ninput_path = \"population-snvs.tsv\"\n\n\
             {common}"
        ),
    )
    .expect("configuración de la primera ejecución");
    let generated = run_binary_into(root, &first, "first");
    let reused = root.join("reused");
    fs::create_dir_all(&reused).expect("directorio del par reutilizado");
    for name in ["population_snvs.tsv", "population_snvs.metadata.json"] {
        fs::copy(generated.join(name), reused.join(name)).expect("copia del par");
    }
    let config = root.join("general.toml");
    fs::write(
        &config,
        format!(
            "config_kind = \"general\"\nschema_version = \"4\"\nseed = \"{SEED}\"\n\n\
             [population_snvs]\nmode = \"reuse\"\n\
             metadata_path = \"reused/population_snvs.metadata.json\"\n\n\
             {common}{VCF_BGZF}"
        ),
    )
    .expect("configuración de la reutilización");
    config
}

/// Ejecuta `run` con el binario del proyecto y devuelve el directorio
/// publicado.
///
/// **La configuración se pasa por una ruta relativa, desde el propio
/// directorio del escenario**: la ruta tal como se escribe se publica en la
/// configuración efectiva y en el manifiesto, y una absoluta cambiaría en cada
/// ejecución.
fn run_binary(root: &Path, config: &Path) -> PathBuf {
    run_binary_into(root, config, "published")
}

/// Como [`run_binary`], publicando en el subdirectorio `output` de `root`.
fn run_binary_into(root: &Path, config: &Path, output: &str) -> PathBuf {
    let destination = root.join(output);
    let output = Command::new(env!("CARGO_BIN_EXE_genome-population-simulator"))
        .current_dir(root)
        .arg("run")
        .arg(config.file_name().expect("nombre de la configuración"))
        .arg("--output")
        .arg(output)
        .output()
        .expect("binario del simulador");
    assert!(
        output.status.success(),
        "la ejecución falló\n{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    destination
}

fn walk(root: &Path, directory: &Path, found: &mut Vec<PathBuf>) {
    for entry in fs::read_dir(directory).expect("directorio publicado") {
        let path = entry.expect("entrada").path();
        if path.is_dir() {
            walk(root, &path, found);
        } else {
            found.push(path.strip_prefix(root).expect("relativa").to_path_buf());
        }
    }
}

/// El contenido descomprimido de un fichero BGZF.
fn decompressed(path: &Path) -> Option<Vec<u8>> {
    let mut text = Vec::new();
    bgzf::io::Reader::new(fs::File::open(path).ok()?)
        .read_to_end(&mut text)
        .ok()?;
    Some(text)
}

/// Huella de **todos** los ficheros publicados: la del fichero y, para los
/// comprimidos, la de su contenido.
fn fingerprint(destination: &Path) -> BTreeMap<String, String> {
    let mut paths = Vec::new();
    walk(destination, destination, &mut paths);
    let mut table = BTreeMap::new();
    for relative in paths {
        let full = destination.join(&relative);
        let name = relative.to_string_lossy().into_owned();
        table.insert(name.clone(), digest(&fs::read(&full).expect("fichero")));
        if name.ends_with(".gz") {
            let content =
                decompressed(&full).unwrap_or_else(|| panic!("{name}: no es un BGZF legible"));
            table.insert(format!("{name}#content"), digest(&content));
        }
    }
    table
}

fn render(table: &BTreeMap<String, String>) -> String {
    table
        .iter()
        .map(|(path, sha)| format!("    (\"{path}\", \"{sha}\"),\n"))
        .collect()
}

fn json(destination: &Path, name: &str) -> Value {
    serde_json::from_slice(&fs::read(destination.join(name)).expect(name)).expect("JSON")
}

/// Las filas de datos del TSV de la matriz publicada, partidas en columnas
/// (`variant_id`, `contig`, `position`, `ref`, `alt`, `population_id`,
/// `alt_af`, `source_id`).
fn matrix_rows(destination: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(destination.join("population_snvs.tsv"))
        .expect("matriz publicada")
        .lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

/// Control positivo de los escenarios 5 y 6: no hay microsatélites, de modo
/// que la huella no es la de un caso que la detección o la absorción deberían
/// cambiar.
fn assert_without_microsatellites(destination: &Path) {
    let effective = json(destination, "effective-config.json");
    let loci = effective.get("repeat_loci");
    assert!(
        loci.is_none_or(|value| value.is_null() || value.as_array().is_some_and(Vec::is_empty)),
        "el escenario no puede declarar microsatélites: {loci:?}"
    );
    assert!(
        !destination.join("repeat_catalog.tsv").exists(),
        "el escenario no puede publicar un catálogo de microsatélites"
    );
}

/// Las filas de datos del catálogo de microsatélites publicado.
fn catalog_rows(destination: &Path) -> Vec<String> {
    fs::read_to_string(destination.join("repeat_catalog.tsv"))
        .expect("catálogo publicado")
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect()
}

/// Control del escenario 5: la matriz publicada lleva de verdad el locus
/// multialélico (dos ALT en la 700), el bialélico y el que sale todo
/// referencia, y el VCF comprimido lleva el multialélico.
fn control_supplied(destination: &Path) {
    assert_without_microsatellites(destination);
    let rows = matrix_rows(destination);
    let alternates_at = |contig: &str, position: &str| -> std::collections::BTreeSet<String> {
        rows.iter()
            .filter(|row| row[1] == contig && row[2] == position)
            .map(|row| row[4].clone())
            .collect()
    };
    assert_eq!(
        alternates_at("chr1", "700").len(),
        2,
        "multialélico: {rows:?}"
    );
    assert_eq!(alternates_at("chr1", "200").len(), 1, "bialélico: {rows:?}");
    assert_eq!(
        alternates_at("chr2", "300").len(),
        1,
        "todo referencia: {rows:?}"
    );
    let vcf = decompressed(&destination.join("outputs/truth.vcf.gz")).expect("VCF comprimido");
    let vcf = String::from_utf8(vcf).expect("UTF-8");
    let record = vcf
        .lines()
        .find(|line| line.starts_with("chr1\t700\t"))
        .expect("registro del multialélico");
    assert!(
        record
            .split('\t')
            .nth(4)
            .is_some_and(|alt| alt.contains(',')),
        "el registro de la 700 tiene que llevar dos ALT: {record}"
    );
}

/// Control del escenario 6: hay filas generadas y la configuración efectiva
/// nombra el modelo `F` diploide.
///
/// **Lo que este control no discrimina:** que `f_diploid` aparezca en la
/// configuración efectiva lo impone la propia entrada, así que no demuestra
/// que el sorteo use `F`. Lo que lo discrimina es la huella: ignorar `F` en el
/// sorteo mata este escenario en la comparación de huellas (cabecera).
fn control_generated(destination: &Path) {
    assert_without_microsatellites(destination);
    assert!(
        !matrix_rows(destination).is_empty(),
        "matriz generada vacía"
    );
    let effective = fs::read_to_string(destination.join("effective-config.json")).expect("JSON");
    assert!(
        effective.contains("f_diploid"),
        "la configuración efectiva tiene que llevar el modelo F diploide"
    );
}

/// Control del escenario 7: el catálogo tiene los seis plantados, ninguno se
/// retiró y la matriz tiene sus cuarenta filas.
fn control_detection_generated(destination: &Path) {
    assert!(
        catalog_rows(destination).len() >= 6,
        "el catálogo tiene que llevar los seis tractos plantados"
    );
    let metadata = json(destination, "repeat_catalog.metadata.json");
    assert_eq!(
        metadata["retired_tracts"],
        serde_json::json!([]),
        "con matriz generada no se retira ningún tracto"
    );
    assert_eq!(
        matrix_rows(destination).len(),
        40,
        "cuarenta filas generadas"
    );
}

/// Control del escenario 8 (**desde la entrega 3 del plan de *indels***): el
/// SNV de la 810 ya no retira el `(CA)10` de 801–820, sino que es **un alelo
/// más** del microsatélite (REQ-IND-70). Se comprueba en los ficheros
/// publicados y con aritmética de aquí:
///
/// - el metadato no retira nada y lista una absorción, la de la fila de la
///   810, en el locus de 801–820;
/// - la tabla de alelos tiene la columna `variant_id` y una fila de origen
///   `population_snvs` con `.` en sus frecuencias, el identificador de la fila
///   y la secuencia del tracto de la referencia **leída del FASTA publicado**
///   con la base 810 cambiada por el `alt` de la matriz;
/// - la verdad no tiene ningún caso SNP en la 810 (sí en la 2000).
fn control_detection_supplied(destination: &Path) {
    let metadata = json(destination, "repeat_catalog.metadata.json");
    let retired = metadata["retired_tracts"]
        .as_array()
        .expect("lista de retirados");
    assert!(retired.is_empty(), "{retired:?}");
    let absorbed = metadata["absorbed_variants"]
        .as_array()
        .expect("lista de absorciones");
    assert_eq!(absorbed.len(), 1, "{absorbed:?}");
    assert_eq!(absorbed[0]["start"], 801, "{absorbed:?}");
    assert_eq!(absorbed[0]["end"], 820, "{absorbed:?}");
    assert_eq!(absorbed[0]["variant"]["position"], 810, "{absorbed:?}");
    let row = matrix_rows(destination)
        .into_iter()
        .find(|row| row[2] == "810")
        .expect("la fila de la 810 sigue en la matriz publicada");
    assert_eq!(
        absorbed[0]["variant"]["id"],
        row[0].as_str(),
        "{absorbed:?}"
    );
    let fasta = fs::read_to_string(destination.join("resources/references/ref-main.fa"))
        .expect("FASTA publicado");
    let chr1: String = fasta
        .split('>')
        .find(|record| record.starts_with("chr1"))
        .expect("chr1")
        .lines()
        .skip(1)
        .collect();
    let mut expected = chr1.as_bytes()[800..820].to_vec();
    assert_eq!(char::from(expected[9]).to_string(), row[3], "la base 810");
    expected[9] = row[4].as_bytes()[0];
    let alleles = fs::read_to_string(destination.join("repeat_alleles.tsv")).expect("alelos");
    let mut lines = alleles.lines();
    assert!(
        lines.next().expect("cabecera").ends_with("\tvariant_id"),
        "{alleles}"
    );
    let absorbed_rows = lines
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|fields| fields[3] == "population_snvs")
        .collect::<Vec<_>>();
    assert_eq!(absorbed_rows.len(), 1, "{alleles}");
    let fields = &absorbed_rows[0];
    assert_eq!(fields[2].as_bytes(), expected.as_slice(), "{alleles}");
    assert_eq!((fields[4], fields[5]), (".", "."), "{alleles}");
    assert_eq!(fields[13], row[0], "{alleles}");
    let truth = fs::read_to_string(destination.join("outputs/truth.jsonl")).expect("verdad");
    let snp_positions = truth
        .lines()
        .map(|line| serde_json::from_str::<Value>(line).expect("JSON"))
        .filter(|record| record["case_kind"] == "snp")
        .map(|record| record["locus"]["start"].as_u64().expect("inicio"))
        .collect::<std::collections::BTreeSet<_>>();
    assert!(!snp_positions.contains(&809), "{snp_positions:?}");
    assert!(snp_positions.contains(&1999), "{snp_positions:?}");
}

/// Control del escenario 9: la ejecución congelada reutilizó de verdad el par
/// —su configuración efectiva enlaza la matriz en modo `reuse`, con la huella
/// del JSON copiado—, la auditoría del par no está vacía y no hay
/// microsatélites.
fn control_reused(destination: &Path) {
    assert_without_microsatellites(destination);
    let metadata = json(
        destination.parent().expect("raíz del escenario"),
        "reused/population_snvs.metadata.json",
    );
    assert!(
        metadata["normalization_audit"]
            .as_array()
            .is_some_and(|groups| !groups.is_empty()),
        "el par reutilizado tiene que llevar una normalización auditada: {}",
        metadata["normalization_audit"]
    );
    let effective = json(destination, "effective-config.json");
    let link = &effective["population_snvs"];
    assert_eq!(link["mode"], "reuse", "{link}");
    let copied = fs::read(
        destination
            .parent()
            .expect("raíz del escenario")
            .join("reused/population_snvs.metadata.json"),
    )
    .expect("par reutilizado");
    assert!(
        link.to_string().contains(&digest(&copied)),
        "la efectiva tiene que enlazar el JSON reutilizado por su huella: {link}"
    );
}

fn check(
    name: &str,
    frozen: &[(&str, &str)],
    build: fn(&Path) -> PathBuf,
    control: fn(&Path),
    required: &[&str],
) {
    let root = temporary();
    fs::create_dir_all(&root).expect("raíz del escenario");
    let _cleanup = TemporaryRoot(root.clone());
    let config = build(&root);
    let destination = run_binary(&root, &config);
    // Control positivo: el escenario es de verdad el que dice ser, de modo que
    // la huella no es la de un caso degenerado.
    control(&destination);
    let observed = fingerprint(&destination);
    for needle in required {
        assert!(
            observed.keys().any(|path| path.contains(needle)),
            "{name}: el escenario tiene que publicar algo que contenga «{needle}»; publicó\n{}",
            render(&observed)
        );
    }
    let expected: BTreeMap<String, String> = frozen
        .iter()
        .map(|(path, sha)| ((*path).to_owned(), (*sha).to_owned()))
        .collect();
    assert_eq!(
        observed,
        expected,
        "{name}: los bytes publicados han cambiado. NO se actualiza el literal sin decidir por \
         escrito que el cambio es intencionado. Tabla observada:\n{}",
        render(&observed)
    );
}

/// Los ficheros que todo escenario de esta línea base tiene que publicar: la
/// matriz (TSV y JSON), la configuración efectiva, el manifiesto, la verdad y
/// el VCF comprimido con su índice.
const COMMON: &[&str] = &[
    "population_snvs.tsv",
    "population_snvs.metadata.json",
    "effective-config.json",
    "manifest.json",
    "outputs/truth.jsonl",
    "outputs/truth.vcf.gz",
    "outputs/truth.vcf.gz.",
];

/// **Escenario 5. Matriz suministrada con loci bialélico, multialélico, todo
/// referencia y nulo, con VCF comprimido: los bytes son los congelados.**
///
/// Muere si cambia el analizador o el orden canónico de la matriz, la
/// agrupación de filas en loci, el sorteo multialélico en ploidía 4, el
/// descarte de los ALT nulos, la verdad, el VCF o su índice, y también si la
/// configuración efectiva v4 o el manifiesto v4 ganan un campo.
#[test]
fn a_supplied_multiallelic_matrix_with_vcf_keeps_its_frozen_bytes() {
    check(
        "matriz suministrada multialélica con VCF",
        SUPPLIED_MULTIALLELIC_WITH_VCF,
        supplied_multiallelic_with_vcf,
        control_supplied,
        COMMON,
    );
}

/// **Escenario 6. Matriz generada estocástica con `F` diploide y regiones
/// ponderadas: los bytes son los congelados.**
#[test]
fn a_generated_stochastic_matrix_with_f_keeps_its_frozen_bytes() {
    check(
        "matriz generada estocástica con F",
        GENERATED_STOCHASTIC_WITH_F,
        generated_stochastic_with_f,
        control_generated,
        COMMON,
    );
}

/// **Escenario 7. Detección con matriz generada: los bytes son los
/// congelados.** La exclusión de los microsatélites en el generador de SNV no
/// puede moverse al añadir la de los *indels*.
#[test]
fn detection_with_a_generated_matrix_keeps_its_frozen_bytes() {
    let mut required = COMMON.to_vec();
    required.extend([
        "repeat_catalog.tsv",
        "repeat_catalog.metadata.json",
        "repeat_alleles.tsv",
    ]);
    check(
        "detección con matriz generada",
        DETECTION_WITH_GENERATED_MATRIX,
        detection_with_generated_matrix,
        control_detection_generated,
        &required,
    );
}

/// **Escenario 8. Detección con un SNV suministrado dentro de un tracto: desde
/// la entrega 3 lo absorbe, y los bytes son los congelados.**
///
/// Recongelado a propósito el 03/11/2026, cuando ese SNV pasó a ser un alelo
/// del microsatélite (DTF-066). Ver la cabecera del fichero.
#[test]
fn detection_with_a_supplied_row_inside_a_tract_keeps_its_frozen_bytes() {
    let mut required = COMMON.to_vec();
    required.extend([
        "repeat_catalog.tsv",
        "repeat_catalog.metadata.json",
        "repeat_alleles.tsv",
    ]);
    check(
        "detección con una fila suministrada dentro de un tracto",
        DETECTION_WITH_SUPPLIED_ROW_INSIDE_A_TRACT,
        detection_with_supplied_row_inside_a_tract,
        control_detection_supplied,
        &required,
    );
}

/// **Escenario 9. Matriz reutilizada: los bytes de la ejecución que reutiliza
/// el par son los congelados.** La entrega 1 del plan de *indels* toca el
/// lector de reutilización; con una matriz solo de SNV no puede mover nada.
#[test]
fn a_reused_matrix_keeps_its_frozen_bytes() {
    check(
        "matriz reutilizada",
        REUSED_MATRIX,
        reused_matrix,
        control_reused,
        &[
            "effective-config.json",
            "manifest.json",
            "outputs/truth.jsonl",
            "outputs/truth.vcf.gz",
            "outputs/truth.vcf.gz.",
        ],
    );
}
