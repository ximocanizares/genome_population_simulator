//! F5.4.2. Oráculo independiente de aceptación sobre los bytes cerrados.
//!
//! La batería no comprueba el oráculo contra el productor: publica un paquete
//! real, construye la **declaración** que F5.4.3 copiará al manifiesto y
//! comprueba que el oráculo la sostiene o la tumba. Cada mutación —de los
//! bytes o de la declaración— se contrasta contra la causa tipada que le
//! corresponde, que es el criterio literal del hito: no basta con que falle,
//! tiene que fallar **por su causa**.
//!
//! Los oráculos internos —identidades DTC-037/DTC-039 y subsemillas
//! DTC-089— se validan contra los catálogos congelados en las unitarias de
//! `src/f5_oracle.rs`, antes de que este fichero los use para nada.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use genome_population_simulator::application::{EffectiveF5Config, load_and_validate_f5_config};
use genome_population_simulator::f5_artifacts::{
    F5_TSV_CONTRACTS, F5ReferenceSequences, F5SuccessArtifacts, F5SuccessRequest,
    write_f5_success_artifacts,
};
use genome_population_simulator::f5_founders::{
    F5FounderAssignment, F5FounderIdentities, F5RealizedFStatus, F5SamplingMode,
    assign_f5_founders, materialize_f5_founder_identities,
};
use genome_population_simulator::f5_layout::{
    F5LayoutRequest, F5PhysicalLayout, build_f5_physical_layout,
};
use genome_population_simulator::f5_oracle::{
    F5_RNG_CATALOG_DECISIONS, F5_RNG_CATALOG_V2_DECISIONS, F5DeclaredAttemptSummary,
    F5DeclaredBounds, F5DeclaredHaplotypeCount, F5DeclaredHaplotypeCountDistribution,
    F5DeclaredIndelSites, F5DeclaredLdBin, F5DeclaredLink, F5DeclaredMode, F5DeclaredRealizedF,
    F5DeclaredSampling, F5DeclaredSpectrumBand, F5DeclaredSubpopulation, F5DeclaredTruthLink,
    F5FailureDeclaration, F5GenotypeModel, F5OracleCause, F5OracleRejection, F5PackageDeclaration,
    audit_f5_failure_package, audit_f5_package, recount_f5_man70,
};
use genome_population_simulator::f5_preflight::{
    F5_DEFAULT_MAX_HAPLOTYPE_ATTEMPTS, F5_DEFAULT_MAX_SWAP_PROPOSALS, F5OtherResources,
    SealedF5Admission, recover_sealed_f5_admission,
};
use genome_population_simulator::f5_search::{F5HaplotypeSearch, search_f5_haplotypes};
use genome_population_simulator::identity::{ExecutionId, SequenceId};
use genome_population_simulator::publication::ExecutionWorkspace;
use sha2::{Digest, Sha256};

static NONCE: AtomicU64 = AtomicU64::new(0);

const EXECUTION: &str = "RUN_AQWGL4DQ5HJMZYWT3U4EDNLTJ4";
const SEED: &str = "a1a2a3a4a5a6a7a8b1b2b3b4b5b6b7b8c1c2c3c4c5c6c7c8d1d2d3d4d5d6d7d8";
const CONTINUOUS_SPECTRUM: &str = "alt_af_min\talt_af_max\tweight\n0.25\t0.75\t1\n";

fn sha256(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    format!("{:x}", hasher.finalize())
}

fn temporary(label: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "gps-f5-oracle-{}-{}-{label}",
        std::process::id(),
        NONCE.fetch_add(1, Ordering::Relaxed)
    ))
}

// ---------------------------------------------------------------------------
// Fixture de escenario
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct Subpopulation<'a> {
    id: &'a str,
    individual_count: u64,
    sampling: Option<&'a str>,
    inbreeding_f: Option<&'a str>,
    keys: bool,
    founder_ids: Option<&'a [&'a str]>,
}

impl<'a> Subpopulation<'a> {
    const fn new(id: &'a str, individual_count: u64) -> Self {
        Self {
            id,
            individual_count,
            sampling: None,
            inbreeding_f: None,
            keys: false,
            founder_ids: None,
        }
    }
    const fn sampling(mut self, mode: &'a str) -> Self {
        self.sampling = Some(mode);
        self
    }
    const fn keys(mut self) -> Self {
        self.keys = true;
        self
    }
    const fn founders(mut self, founder_ids: &'a [&'a str]) -> Self {
        self.founder_ids = Some(founder_ids);
        self
    }
}

#[derive(Clone)]
struct Substitution<'a> {
    population: &'a str,
    block_index: u64,
    mode: &'a str,
    tolerance: Option<&'a str>,
}

struct Fixture<'a> {
    subpopulations: Vec<Subpopulation<'a>>,
    overrides: Vec<Substitution<'a>>,
    block_count: u64,
    block_length: u64,
    /// Secuencias que reciben bloques.
    sequences: u64,
    /// Secuencias adicionales compuestas solo de `N`: la referencia las retiene
    /// y el layout no las puebla, que es el caso que DTC-089 declara explícito.
    barren_sequences: u64,
    weights: Vec<&'a str>,
    gap: u64,
    spectrum: &'a str,
    bins: Vec<(u64, u64, f64, f64)>,
    max_haplotype_attempts: u64,
    max_swap_proposals: u64,
    ploidy: u64,
    seed: &'a str,
    slack: u64,
    scenario_inbreeding: Option<&'a str>,
    /// `(lambda, h_min, h_max)` de la distribución del recuento haplotípico.
    /// `None` escribe un metadata v1 idéntico al de antes de esta ampliación.
    haplotype_count_distribution: Option<(&'a str, u64, u64)>,
    /// Objeto `indel_sites` literal del metadata (DTC-107), o `None`.
    indel_sites: Option<&'a str>,
}

impl Default for Fixture<'_> {
    fn default() -> Self {
        Self {
            subpopulations: vec![Subpopulation::new("P1", 1)],
            overrides: Vec::new(),
            block_count: 2,
            block_length: 3,
            sequences: 1,
            barren_sequences: 0,
            weights: vec!["0.5", "0.5"],
            gap: 1,
            spectrum: CONTINUOUS_SPECTRUM,
            bins: vec![(1, 1, 1.0, 0.05), (2, 2, 1.0, 0.05)],
            max_haplotype_attempts: 32,
            max_swap_proposals: 256,
            ploidy: 2,
            seed: SEED,
            slack: 1,
            scenario_inbreeding: None,
            haplotype_count_distribution: None,
            indel_sites: None,
        }
    }
}

impl Fixture<'_> {
    /// Escribe los documentos y devuelve la ruta del general y las longitudes
    /// de las secuencias, que el escritor necesita para `truth.jsonl`.
    fn write(&self, root: &Path) -> (PathBuf, Vec<(String, u64)>) {
        let scenario_directory = root.join("authoring/scenarios");
        let profile_directory = scenario_directory.join("profiles");
        fs::create_dir_all(&profile_directory).expect("profile directory");
        fs::create_dir_all(root.join("authoring/references")).expect("reference directory");

        let mut ld_rows = String::from(
            "population_profile_id\tdistance_start_bp\tdistance_end_bp\ttarget_mean_r2\tmax_abs_error\n",
        );
        let mut sorted = self
            .subpopulations
            .iter()
            .map(|subpopulation| subpopulation.id)
            .collect::<Vec<_>>();
        sorted.sort_unstable();
        for population in &sorted {
            for (start, end, target, tolerance) in &self.bins {
                ld_rows.push_str(&format!(
                    "{population}\t{start}\t{end}\t{target}\t{tolerance}\n"
                ));
            }
        }

        let length = self.block_length;
        let mut weight_rows = String::from("haplotype_rank\tweight\n");
        for (rank, weight) in self.weights.iter().enumerate() {
            weight_rows.push_str(&format!("{rank}\t{weight}\n"));
        }
        let files = [
            (
                "block_lengths.tsv",
                "f5_block_length_profile",
                format!("length_min_bp\tlength_max_bp\tweight\n{length}\t{length}\t1\n"),
            ),
            (
                "snp_gaps.tsv",
                "f5_snp_gap_profile",
                format!(
                    "gap_min_bp\tgap_max_bp\tweight\n{}\t{}\t1\n",
                    self.gap, self.gap
                ),
            ),
            (
                "snp_spectrum.tsv",
                "f5_snp_spectrum",
                self.spectrum.to_owned(),
            ),
            ("haplotype_weights.tsv", "f5_haplotype_weights", weight_rows),
            ("ld_profile.tsv", "f5_ld_profile", ld_rows),
        ];
        let links = files
            .iter()
            .map(|(name, kind, contents)| {
                fs::write(profile_directory.join(name), contents).expect("profile file");
                format!(
                    r#"{{"artifact_kind":"{kind}","schema_version":"1","path":"{name}","size_bytes":{},"sha256":"{}"}}"#,
                    contents.len(),
                    sha256(contents.as_bytes())
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let metadata = match self.haplotype_count_distribution {
            None => format!(
                r#"{{"profile_kind":"f5_generation_profile","schema_version":"1","profile_id":"profile","provenance_kind":"user_supplied","source_citation":"test","source_license":null,"source_sha256":null,"files":[{links}]}}"#
            ),
            Some((lambda, minimum, maximum)) => format!(
                r#"{{"profile_kind":"f5_generation_profile","schema_version":"2","profile_id":"profile","provenance_kind":"user_supplied","source_citation":"test","source_license":null,"source_sha256":null,"haplotype_count_distribution":{{"algorithm":"poisson-count-v1","lambda":{lambda},"h_min":{minimum},"h_max":{maximum}}},"files":[{links}]}}"#
            ),
        };
        let metadata = match self.indel_sites {
            None => metadata,
            Some(object) => metadata.replace(
                r#","files":["#,
                &format!(r#","indel_sites":{object},"files":["#),
            ),
        };
        fs::write(profile_directory.join("profile.metadata.json"), &metadata).expect("metadata");

        let bases = b"ACGT";
        assert!(
            self.sequences >= 1 && self.block_count.is_multiple_of(self.sequences),
            "cada secuencia poblada debe recibir el mismo número entero de bloques"
        );
        let span =
            usize::try_from(self.block_length * (self.block_count / self.sequences) * self.slack)
                .expect("span");
        let mut fasta = String::new();
        let mut lengths = Vec::new();
        for ordinal in 0..self.sequences {
            let sequence = (0..span)
                .map(|index| char::from(bases[(index + ordinal as usize) % 4]))
                .collect::<String>();
            let id = format!("chr{}", ordinal + 1);
            fasta.push_str(&format!(">{id}\n{sequence}\n"));
            lengths.push((id, span as u64));
        }
        for ordinal in 0..self.barren_sequences {
            // Sin base elegible no hay tramo y, por tanto, ningún bloque.
            let id = format!("barren{}", ordinal + 1);
            fasta.push_str(&format!(">{id}\n{}\n", "N".repeat(span)));
            lengths.push((id, span as u64));
        }
        fs::write(root.join("authoring/references/ref.fa"), &fasta).expect("reference");
        let general = root.join("authoring/general.toml");
        fs::write(
            &general,
            format!(
                "config_kind = \"general\"\nschema_version = \"3\"\nseed = \"{}\"\nploidy = {}\nreference_id = \"ref\"\nreference_path = \"references/ref.fa\"\nreference_sha256 = \"{}\"\n\n[f5_scenario]\nscenario_id = \"scenario\"\nscenario_path = \"scenarios/scenario.toml\"\n",
                self.seed,
                self.ploidy,
                sha256(fasta.as_bytes())
            ),
        )
        .expect("general");

        let mut subpopulations = String::new();
        let mut founder_count = 0_u64;
        for subpopulation in &self.subpopulations {
            founder_count += subpopulation.individual_count;
            let founders = subpopulation.founder_ids.map_or_else(
                || {
                    (0..subpopulation.individual_count)
                        .map(|index| format!("\"{}-I{index}\"", subpopulation.id))
                        .collect::<Vec<_>>()
                        .join(", ")
                },
                |ids| {
                    ids.iter()
                        .map(|id| format!("\"{id}\""))
                        .collect::<Vec<_>>()
                        .join(", ")
                },
            );
            let field = if subpopulation.keys {
                "founder_keys"
            } else {
                "founder_ids"
            };
            subpopulations.push_str(&format!(
                "\n[[subpopulations]]\npopulation_id = \"{}\"\nindividual_count = {}\n{field} = [{founders}]\n",
                subpopulation.id, subpopulation.individual_count
            ));
            if let Some(mode) = subpopulation.sampling {
                subpopulations.push_str(&format!("sampling = \"{mode}\"\n"));
            }
            if let Some(value) = subpopulation.inbreeding_f {
                subpopulations.push_str(&format!("inbreeding_f = {value}\n"));
            }
        }
        let mut overrides = String::new();
        for substitution in &self.overrides {
            overrides.push_str(&format!(
                "\n[[sampling_overrides]]\npopulation_id = \"{}\"\nblock_index = {}\nmode = \"{}\"\n",
                substitution.population, substitution.block_index, substitution.mode
            ));
            if let Some(tolerance) = substitution.tolerance {
                overrides.push_str(&format!("controlled_max_abs_error = {tolerance}\n"));
            }
        }
        fs::write(
            scenario_directory.join("scenario.toml"),
            format!(
                "config_kind = \"f5_scenario\"\nschema_version = \"1\"\nscenario_id = \"scenario\"\nfounder_count = {founder_count}\n\n[f5]\nprofile_metadata_path = \"profiles/profile.metadata.json\"\nprofile_metadata_sha256 = \"{}\"\nmax_layout_attempts = 8\nmax_haplotype_attempts = {}\nmax_swap_proposals = {}\nmax_haplotype_cells = 65536\nblock_count = {}\n{}{subpopulations}{overrides}",
                sha256(metadata.as_bytes()),
                self.max_haplotype_attempts,
                self.max_swap_proposals,
                self.block_count,
                self.scenario_inbreeding
                    .map_or(String::new(), |value| format!("inbreeding_f = {value}\n")),
            ),
        )
        .expect("scenario");
        (general, lengths)
    }
}

// ---------------------------------------------------------------------------
// Cadena productiva y publicación
// ---------------------------------------------------------------------------

struct Chain {
    config: EffectiveF5Config,
    sealed: SealedF5Admission,
    layout: F5PhysicalLayout,
    search: F5HaplotypeSearch,
    assignment: F5FounderAssignment,
    identities: F5FounderIdentities,
    sequences: F5ReferenceSequences,
    root: PathBuf,
}

impl Drop for Chain {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.root);
    }
}

fn build_chain(root: &Path, fixture: &Fixture<'_>) -> Chain {
    let (general, lengths) = fixture.write(root);
    let config = load_and_validate_f5_config(&general).expect("configuración F5 admitida");
    let sealed = recover_sealed_f5_admission(&config, F5OtherResources::default())
        .expect("admisión sellada");
    let execution = ExecutionId::parse(EXECUTION, "test").expect("execution");
    let layout = build_f5_physical_layout(
        F5LayoutRequest::new(&config, &sealed, &execution).expect("solicitud de layout"),
    )
    .expect("layout físico");
    let search = search_f5_haplotypes(&config, &sealed, &execution, &layout)
        .expect("búsqueda haplotípica terminada");
    let assignment =
        assign_f5_founders(&config, &sealed, &search).expect("asignación fundadora completa");
    let identities = materialize_f5_founder_identities(
        &config,
        &sealed,
        &execution,
        &layout,
        &search,
        &assignment,
    )
    .expect("identidades fundadoras materializadas");
    let mut sequences = F5ReferenceSequences::new();
    for (id, length) in lengths {
        assert!(sequences.insert(SequenceId::parse(id, "test").expect("sequence"), length));
    }
    Chain {
        config,
        sealed,
        layout,
        search,
        assignment,
        identities,
        sequences,
        root: root.to_path_buf(),
    }
}

/// Un paquete F5.4.1 escrito en el provisional, con sus bytes accesibles.
struct Published {
    chain: Chain,
    payload: PathBuf,
    artifacts: F5SuccessArtifacts,
}

impl Published {
    fn bytes(&self, relative: &str) -> Vec<u8> {
        fs::read(self.payload.join(relative)).unwrap_or_else(|_| panic!("artefacto {relative}"))
    }
}

fn payload_of(root: &Path, destination: &Path) -> PathBuf {
    let name = destination.file_name().expect("name").to_string_lossy();
    fs::read_dir(root)
        .expect("root")
        .map(|entry| entry.expect("entry").path())
        .find(|path| {
            path.file_name().is_some_and(|value| {
                value
                    .to_string_lossy()
                    .starts_with(&format!(".{name}.gps-incomplete-"))
            })
        })
        .expect("provisional")
        .join("payload")
}

fn publish(label: &str, fixture: &Fixture<'_>) -> Published {
    let root = temporary(label);
    fs::create_dir_all(&root).expect("root");
    let chain = build_chain(&root, fixture);
    publish_chain(chain)
}

fn publish_chain(mut chain: Chain) -> Published {
    let destination = chain.root.join("published");
    let mut workspace = ExecutionWorkspace::create(&destination).expect("workspace");
    let execution = ExecutionId::parse(EXECUTION, "test").expect("execution");
    let artifacts = {
        let request = F5SuccessRequest::new(
            &chain.config,
            &chain.sealed,
            &execution,
            &chain.layout,
            &chain.search,
            &chain.assignment,
            &chain.sequences,
        )
        .expect("solicitud de publicación");
        write_f5_success_artifacts(&mut workspace, &request, &mut chain.identities)
            .expect("paquete F5.4.1 escrito")
    };
    let payload = payload_of(&chain.root, &destination);
    Published {
        chain,
        payload,
        artifacts,
    }
}

/// Directorio temporal que se borra aunque la prueba falle: sin él, una
/// aserción rota deja restos en `/tmp`.
struct TempDir(PathBuf);

impl TempDir {
    fn new(label: &str) -> Self {
        let root = temporary(label);
        fs::create_dir_all(&root).expect("destino temporal");
        Self(root)
    }
    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// ---------------------------------------------------------------------------
// La declaración que el oráculo juzga
// ---------------------------------------------------------------------------

fn declared_mode(mode: F5SamplingMode) -> F5DeclaredMode {
    match mode {
        F5SamplingMode::Probabilistic => F5DeclaredMode::Probabilistic,
        F5SamplingMode::Controlled => F5DeclaredMode::Controlled,
    }
}

/// Construye la declaración exactamente como F5.4.3 la copiará al manifiesto.
///
/// El oráculo no recibe ninguna de estas estructuras: recibe sus cifras, y las
/// contrasta contra los bytes.
/// H publicado de cada bloque×subpoblación, en el orden canónico
/// `(population_id, block_id)`; vacío cuando el perfil no declara la
/// distribución, que es lo que el oráculo exige en ese caso.
fn declared_haplotype_counts(
    profile: &genome_population_simulator::f5_profile::F5Profile,
    search: &F5HaplotypeSearch,
) -> Vec<F5DeclaredHaplotypeCount> {
    if profile.haplotype_count_distribution().is_none() {
        return Vec::new();
    }
    let mut rows = search
        .blocks()
        .iter()
        .map(|block| F5DeclaredHaplotypeCount {
            population_id: block.population_id().as_str().to_owned(),
            block_id: block.block_id().as_str().to_owned(),
            haplotype_count: block.matrix().haplotype_count() as u64,
        })
        .collect::<Vec<_>>();
    rows.sort_by(|left, right| {
        (&left.population_id, &left.block_id).cmp(&(&right.population_id, &right.block_id))
    });
    rows
}

fn declaration_for(published: &Published) -> F5PackageDeclaration {
    let chain = &published.chain;
    let config = &chain.config;
    let sealed = &chain.sealed;
    let profile = config.profile();
    let scenario = config.declared_scenario();
    let mut subpopulations = Vec::new();
    for roster in chain.assignment.rosters() {
        let inbreeding_f = chain
            .assignment
            .f_realized()
            .iter()
            .find(|row| row.population_id() == roster.population_id())
            .and_then(genome_population_simulator::f5_founders::F5RealizedF::target_f);
        subpopulations.push(F5DeclaredSubpopulation {
            population_id: roster.population_id().as_str().to_owned(),
            individual_count: roster.individual_count(),
            inbreeding_f,
        });
    }
    let sampling = chain
        .assignment
        .sampling()
        .iter()
        .map(|row| F5DeclaredSampling {
            population_id: row.population_id().as_str().to_owned(),
            block_id: row.block_id().as_str().to_owned(),
            requested_mode: declared_mode(row.requested_mode()),
            effective_mode: declared_mode(row.effective_mode()),
            controlled_max_abs_error_declared: row.controlled_max_abs_error_declared(),
            controlled_max_abs_error_effective: row.controlled_max_abs_error_effective(),
        })
        .collect();
    let f_realized = chain
        .assignment
        .f_realized()
        .iter()
        .map(|row| F5DeclaredRealizedF {
            population_id: row.population_id().as_str().to_owned(),
            block_id: row.block_id().as_str().to_owned(),
            target_f: row.target_f(),
            status: match row.status() {
                F5RealizedFStatus::Evaluated => "evaluated".to_owned(),
                F5RealizedFStatus::NotApplicable => "not_applicable".to_owned(),
            },
            value: row.value(),
        })
        .collect();
    let mut ld_bins = Vec::new();
    for subpopulation in &subpopulations {
        for bin in profile
            .ld_bins(&subpopulation.population_id)
            .expect("bins LD del perfil")
        {
            ld_bins.push(F5DeclaredLdBin {
                population_id: subpopulation.population_id.clone(),
                distance_start_bp: bin.distance_start_bp(),
                distance_end_bp: bin.distance_end_bp(),
                target_mean_r2: bin.target_mean_r2(),
                max_abs_error: bin.max_abs_error(),
            });
        }
    }
    let artifacts = published
        .artifacts
        .artifacts()
        .iter()
        .map(|link| F5DeclaredLink {
            artifact_id: link.artifact_id().to_owned(),
            artifact_kind: link.artifact_kind().to_owned(),
            schema_version: link.schema_version().to_owned(),
            path: link.path().to_owned(),
            size_bytes: link.size_bytes(),
            sha256: link.sha256().to_owned(),
        })
        .collect();
    let truth = published.artifacts.truth();
    F5PackageDeclaration {
        scenario_id: config.scenario_id().to_owned(),
        execution_id: EXECUTION.to_owned(),
        reference_id: config.reference_id().to_owned(),
        reference_sha256: sealed.reference_sha256().to_owned(),
        seed: config.seed().to_owned(),
        ploidy: config.ploidy(),
        profile_id: sealed.profile_id().to_owned(),
        profile_metadata_sha256: sealed.profile_metadata_sha256().to_owned(),
        haplotype_weights: profile.haplotype_weights().to_vec(),
        haplotype_count_distribution: profile.haplotype_count_distribution().map(|distribution| {
            F5DeclaredHaplotypeCountDistribution {
                lambda: distribution.lambda(),
                minimum: distribution.minimum(),
                maximum: distribution.maximum(),
            }
        }),
        haplotype_counts: declared_haplotype_counts(profile, &chain.search),
        indel_sites: profile.indel_sites().map(|declared| {
            let report = chain.layout.indel_report().expect("recuento de clases");
            F5DeclaredIndelSites {
                site_fraction: declared.site_fraction(),
                insertion_fraction: declared.insertion_fraction(),
                length_geometric_p: declared.length_geometric_p(),
                max_length: declared.max_length(),
                insertions: report.insertions(),
                deletions: report.deletions(),
                snp_fallbacks: report.snp_fallbacks(),
                reference_path: config.reference_path().to_path_buf(),
            }
        }),
        snp_spectrum: profile
            .snp_spectrum()
            .iter()
            .map(|band| F5DeclaredSpectrumBand {
                alt_af_min: band.minimum(),
                alt_af_max: band.maximum(),
                weight: band.weight(),
            })
            .collect(),
        subpopulations,
        sampling,
        f_realized,
        ld_bins,
        normalizations: profile.normalizations().to_vec(),
        artifacts,
        truth: F5DeclaredTruthLink {
            artifact_id: truth.artifact_id().to_owned(),
            artifact_kind: truth.artifact_kind().to_owned(),
            schema_version: truth.schema_version().to_owned(),
            projection_version: truth.projection_version().to_owned(),
            path: truth.path().to_owned(),
            size_bytes: truth.size_bytes(),
            sha256: truth.sha256().to_owned(),
        },
        bounds: F5DeclaredBounds {
            block_count: sealed.block_count(),
            eligible_bases: sealed.eligible_bases(),
            site_bound_per_block: sealed.site_bound_per_block(),
            bin_count_total: sealed.bin_count_total(),
            max_haplotype_attempts: scenario
                .max_haplotype_attempts
                .as_ref()
                .map_or(F5_DEFAULT_MAX_HAPLOTYPE_ATTEMPTS, |value| *value.value()),
            max_swap_proposals: scenario
                .max_swap_proposals
                .as_ref()
                .map_or(F5_DEFAULT_MAX_SWAP_PROPOSALS, |value| *value.value()),
            tsv_rows_bound: sealed.tsv_rows_bound(),
            json_rows_bound: sealed.json_rows_bound(),
            output_bytes: sealed.output_bytes(),
            output_limit_bytes: sealed.output_limit_bytes(),
        },
        id_catalog_id: "id-catalog-v4".to_owned(),
        // v2 exactamente cuando el perfil declara una distribución de recuentos.
        rng_catalog_id: if profile.haplotype_count_distribution().is_some() {
            "f5-rng-catalog-v2"
        } else {
            "f5-rng-catalog-v1"
        }
        .to_owned(),
        attempt_summary: F5DeclaredAttemptSummary {
            layout_attempts_used: chain.layout.successful_attempt_index() + 1,
            haplotype_attempts_total: chain.search.haplotype_attempts_total(),
            max_attempt_index: chain.search.max_attempt_index(),
        },
    }
}

/// Copia el paquete publicado a un destino propio y mutable.
struct Staged {
    root: PathBuf,
    declaration: F5PackageDeclaration,
}

impl Drop for Staged {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.root);
    }
}

impl Staged {
    fn new(published: &Published, label: &str) -> Self {
        let root = temporary(label);
        fs::create_dir_all(root.join("outputs")).expect("destino");
        for contract in &F5_TSV_CONTRACTS {
            fs::write(root.join(contract.path()), published.bytes(contract.path()))
                .expect("copia del artefacto");
        }
        fs::write(
            root.join("outputs/truth.jsonl"),
            published.bytes("outputs/truth.jsonl"),
        )
        .expect("copia de la proyección");
        Self {
            root,
            declaration: declaration_for(published),
        }
    }

    fn text(&self, relative: &str) -> String {
        fs::read_to_string(self.root.join(relative)).expect("artefacto legible")
    }

    /// Reescribe un artefacto **y su enlace**, de modo que la mutación se
    /// juzgue por su semántica y no por la huella que ya la delataría.
    fn rewrite(&mut self, relative: &str, contents: &str) {
        fs::write(self.root.join(relative), contents).expect("artefacto reescrito");
        let size = contents.len() as u64;
        let digest = sha256(contents.as_bytes());
        if relative == "outputs/truth.jsonl" {
            self.declaration.truth.size_bytes = size;
            self.declaration.truth.sha256 = digest;
            return;
        }
        let link = self
            .declaration
            .artifacts
            .iter_mut()
            .find(|link| link.path == relative)
            .expect("enlace del artefacto");
        link.size_bytes = size;
        link.sha256 = digest;
    }

    fn audit(&self) -> Result<(), F5OracleCause> {
        audit_f5_package(&self.root, &self.declaration)
            .map(|_| ())
            .map_err(|rejection| rejection.cause())
    }
}

// ---------------------------------------------------------------------------
// Fixtures de cobertura
// ---------------------------------------------------------------------------

/// Dos subpoblaciones con censos distintos, dos secuencias con dos bloques
/// cada una, una secuencia estéril que la referencia retiene, ploidía 2,
/// modos mixtos y fundadores aportados frente a derivados.
fn wide_fixture<'a>() -> Fixture<'a> {
    Fixture {
        subpopulations: vec![
            Subpopulation::new("PA", 2).founders(&["zeta", "alfa"]),
            Subpopulation::new("PB", 1).keys().sampling("controlled"),
        ],
        overrides: vec![Substitution {
            population: "PA",
            block_index: 2,
            mode: "controlled",
            tolerance: None,
        }],
        block_count: 4,
        sequences: 2,
        barren_sequences: 1,
        block_length: 3,
        weights: vec!["0.5", "0.5"],
        bins: vec![(1, 1, 1.0, 0.05), (2, 2, 1.0, 0.05)],
        max_haplotype_attempts: 256,
        max_swap_proposals: 1024,
        ..Fixture::default()
    }
}

/// Bloques con hueco 2: las distancias realizadas son 2 y 4, de modo que dos
/// bins del perfil quedan `not_applicable` y dos `evaluated`.
fn sparse_fixture<'a>() -> Fixture<'a> {
    Fixture {
        block_length: 5,
        gap: 2,
        block_count: 2,
        bins: vec![
            (1, 1, 1.0, 0.05),
            (2, 2, 1.0, 0.05),
            (3, 3, 1.0, 0.05),
            (4, 4, 1.0, 0.05),
        ],
        max_haplotype_attempts: 512,
        max_swap_proposals: 2048,
        ..Fixture::default()
    }
}

/// Perfil diádico de cuatro pesos distintos: `1/2, 1/4, 1/8, 1/8`.
fn dyadic_fixture<'a>() -> Fixture<'a> {
    Fixture {
        weights: vec!["0.5", "0.25", "0.125", "0.125"],
        block_length: 3,
        bins: vec![(1, 2, 0.25, 0.05)],
        max_haplotype_attempts: 512,
        max_swap_proposals: 2048,
        ..Fixture::default()
    }
}

// ---------------------------------------------------------------------------
// Aceptación
// ---------------------------------------------------------------------------

#[test]
fn the_oracle_accepts_a_whole_published_package_and_summarises_it() {
    let published = publish("accept", &wide_fixture());
    let staged = Staged::new(&published, "accept-stage");
    let report = audit_f5_package(&staged.root, &staged.declaration).expect("paquete válido");
    assert_eq!(report.copies(), published.artifacts.copy_count());
    assert_eq!(report.genotypes(), published.artifacts.genotype_count());
    assert!(!report.initialization_summaries().is_empty());
    for summary in report.initialization_summaries() {
        assert!(summary.recount_matches());
        assert_eq!(
            summary.recount_source(),
            "outputs/truth.jsonl#f5-founder-truth-projection-v2"
        );
        assert_eq!(
            summary.realized_genotype_counts(),
            summary.recounted_genotype_counts()
        );
        assert_eq!(
            summary.realized_genotype_counts().len(),
            usize::from(summary.ploidy()) + 1
        );
        assert_eq!(
            summary.realized_genotype_counts().iter().sum::<u64>(),
            summary.individual_count()
        );
        let probabilities: f64 = summary.expected_genotype_probabilities().iter().sum();
        assert!((probabilities - 1.0).abs() < 1e-9, "{probabilities}");
        assert_eq!(
            summary.expected_genotype_frequencies(),
            summary.expected_genotype_probabilities()
        );
        let expected_total: f64 = summary.expected_genotype_counts().iter().sum();
        assert!(
            (expected_total - summary.individual_count() as f64).abs() < 1e-9,
            "{expected_total}"
        );
        let recounted: f64 = summary.recounted_genotype_frequencies().iter().sum();
        assert!((recounted - 1.0).abs() < 1e-12, "{recounted}");
    }
    // Los dos modos del escenario producen los dos modelos que les tocan.
    let models: Vec<F5GenotypeModel> = report
        .initialization_summaries()
        .iter()
        .map(genome_population_simulator::f5_oracle::F5InitializationSummary::model)
        .collect();
    assert!(models.contains(&F5GenotypeModel::Hwe), "{models:?}");
    assert!(
        models.contains(&F5GenotypeModel::ControlledHweConditionedCounts),
        "{models:?}"
    );
    // Las cotas consumidas caben en las selladas.
    assert!(report.resources().tsv_rows() <= staged.declaration.bounds.tsv_rows_bound);
    // Cifra exacta del fixture ancho: 3 fundadores + 2 subpoblaciones + 8
    // filas de muestreo + 8 de F realizado + 24 resúmenes MAN-70
    // (2 subpoblaciones × 4 bloques × 3 sitios) + 2×5 filas de normalización
    // (1+1+1 intervalos y 2 pesos) + 9 objetos fijos.
    assert_eq!(
        report.resources().observable_json_rows(),
        3 + 2 + 8 + 8 + 24 + 10 + 9
    );
    assert!(report.resources().observable_json_rows() <= staged.declaration.bounds.json_rows_bound);
    assert_eq!(
        report.resources().truth_records(),
        1 + report.copies() + report.genotypes()
    );
    assert!(report.resources().output_bytes() <= staged.declaration.bounds.output_bytes);
}

/// El recuento MAN-70 abre `truth.jsonl` y nada más: se ejecuta sobre un
/// directorio donde **no existe ningún TSV ni ningún manifiesto**.
#[test]
fn the_man70_recount_needs_only_the_founder_truth() {
    let published = publish("recount", &wide_fixture());
    let directory = TempDir::new("recount-alone");
    let root = directory.path();
    let truth = root.join("truth.jsonl");
    fs::write(&truth, published.bytes("outputs/truth.jsonl")).expect("copia");
    let recount = recount_f5_man70(&truth).expect("recuento independiente");
    assert_eq!(recount.copies(), published.artifacts.copy_count());
    assert_eq!(recount.genotypes(), published.artifacts.genotype_count());
    assert_eq!(recount.execution_id(), EXECUTION);
    assert!(!recount.loci().is_empty());
    for locus in recount.loci() {
        assert_eq!(locus.counts().len(), usize::from(recount.ploidy()) + 1);
        assert_eq!(locus.counts().iter().sum::<u64>(), locus.individual_count());
    }
    // El recuento no lee ninguna otra ruta: el directorio solo tiene la verdad.
    let entries: Vec<String> = fs::read_dir(root)
        .expect("directorio")
        .map(|entry| {
            entry
                .expect("entrada")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    assert_eq!(entries, vec!["truth.jsonl".to_owned()]);
}

// ---------------------------------------------------------------------------
// Mutación aislada de los bytes
// ---------------------------------------------------------------------------

fn replace_once(text: &str, from: &str, to: &str) -> String {
    let at = text
        .find(from)
        .unwrap_or_else(|| panic!("el fixture no contiene {from:?}"));
    format!("{}{to}{}", &text[..at], &text[at + from.len()..])
}

fn replace_after(text: &str, anchor: &str, from: &str, to: &str) -> String {
    // El ancla se consume: buscar `from` desde su inicio acertaría dentro de la
    // propia clave y dejaría el valor intacto, que es el falso negativo que la
    // revisión de F5.4.2 destapó en «case_id ajeno».
    let start = text
        .find(anchor)
        .unwrap_or_else(|| panic!("el fixture no contiene el ancla {anchor:?}"))
        + anchor.len();
    let at = start
        + text[start..]
            .find(from)
            .unwrap_or_else(|| panic!("el fixture no contiene {from:?} tras {anchor:?}"));
    format!("{}{to}{}", &text[..at], &text[at + from.len()..])
}

/// Suma uno al primer entero decimal que aparece tras el ancla.
fn bump_number_after(text: &str, anchor: &str) -> String {
    let start = text.find(anchor).expect("ancla") + anchor.len();
    let end = start
        + text[start..]
            .find(|character: char| !character.is_ascii_digit())
            .expect("fin del entero");
    let value: u64 = text[start..end].parse().expect("entero");
    format!("{}{}{}", &text[..start], value + 1, &text[end..])
}

/// Cambia el dígito binario que sigue al ancla.
fn flip_digit_after(text: &str, anchor: &str) -> String {
    let at = text.find(anchor).expect("ancla") + anchor.len();
    let flipped = if text.as_bytes()[at] == b'0' {
        '1'
    } else {
        '0'
    };
    format!("{}{flipped}{}", &text[..at], &text[at + 1..])
}

/// Rota la base canónica que sigue al ancla.
fn rotate_base_after(text: &str, anchor: &str) -> String {
    let at = text.find(anchor).expect("ancla") + anchor.len();
    let rotated = match text.as_bytes()[at] {
        b'A' => 'C',
        b'C' => 'G',
        b'G' => 'T',
        _ => 'A',
    };
    format!("{}{rotated}{}", &text[..at], &text[at + 1..])
}

fn cell(text: &str, row: usize, column: usize) -> String {
    text.lines()
        .nth(row + 1)
        .expect("fila")
        .split('\t')
        .nth(column)
        .expect("columna")
        .to_owned()
}

fn set_cell(text: &str, row: usize, column: usize, value: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut columns: Vec<String> = lines[row + 1].split('\t').map(str::to_owned).collect();
    columns[column] = value.to_owned();
    lines[row + 1] = columns.join("\t");
    format!("{}\n", lines.join("\n"))
}

fn swap_rows(text: &str, left: usize, right: usize) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines.swap(left + 1, right + 1);
    format!("{}\n", lines.join("\n"))
}

/// Muta un carácter Base32 del identificador de una celda.
fn damage_identifier(text: &str, row: usize, column: usize) -> String {
    let value = cell(text, row, column);
    let mut bytes = value.into_bytes();
    let last = bytes.len() - 1;
    bytes[last] = if bytes[last] == b'A' { b'B' } else { b'A' };
    set_cell(text, row, column, &String::from_utf8(bytes).expect("UTF-8"))
}

const LAYOUT_PATH: &str = "outputs/f5-block-layout.tsv";
const SITES_PATH: &str = "outputs/f5-sites.tsv";
const HAPLOTYPES_PATH: &str = "outputs/f5-haplotypes.tsv";
const FREQUENCIES_PATH: &str = "outputs/f5-frequencies.tsv";
const LD_PATH: &str = "outputs/f5-ld-evaluation.tsv";
const FOUNDERS_PATH: &str = "outputs/f5-founders.tsv";
const ATTEMPTS_PATH: &str = "outputs/f5-attempts.tsv";
const TRUTH_PATH: &str = "outputs/truth.jsonl";

/// Una corrupción aislada y la causa **exacta** con la que debe morir.
struct ByteMutation {
    name: &'static str,
    path: &'static str,
    cause: F5OracleCause,
    apply: fn(&str) -> String,
}

/// La primera base canónica que no es ninguna de las dos dadas.
fn other_base(reference: &str, alternate: &str) -> String {
    ["A", "C", "G", "T"]
        .into_iter()
        .find(|base| *base != reference && *base != alternate)
        .expect("una tercera base")
        .to_owned()
}

/// Borra la **última** fila por `site_id` de la primera unidad marginal. Antes
/// del cierre real de unidad nada lo detectaba directamente: moría de rebote
/// por `max_marginal_error` o por el `pair_count` de un bin, con causa ajena.
fn drop_last_site_of_first_unit(text: &str) -> String {
    let rows: Vec<&str> = text.lines().skip(1).collect();
    let first: Vec<&str> = rows[0].split('\t').collect();
    let last = rows
        .iter()
        .rposition(|row| {
            let fields: Vec<&str> = row.split('\t').collect();
            fields[0] == first[0] && fields[1] == first[1]
        })
        .expect("última fila de la unidad");
    assert!(
        last > 0,
        "fixture degenerado: la unidad tiene un solo sitio"
    );
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines.remove(last + 1);
    format!("{}\n", lines.join("\n"))
}

/// Mueve `target_alt_af` **y su error** dejando intacto el máximo de su unidad,
/// de modo que ni `abs_error` ni `max_marginal_error` del mejor intento lo
/// delatan: solo rehacer el sorteo `marginal_spectrum` lo hace.
fn move_target_marginal(text: &str) -> String {
    let rows: Vec<Vec<String>> = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect();
    let mut maximum: BTreeMap<(String, String), f64> = BTreeMap::new();
    for row in &rows {
        let error: f64 = row[6].parse().expect("error");
        let slot = maximum
            .entry((row[0].clone(), row[1].clone()))
            .or_insert(0.0);
        if error > *slot {
            *slot = error;
        }
    }
    for (index, row) in rows.iter().enumerate() {
        let error: f64 = row[6].parse().expect("error");
        let group = maximum[&(row[0].clone(), row[1].clone())];
        // El objetivo pasa a ser la frecuencia realizada: el error nuevo es
        // cero, estrictamente menor que el máximo de su unidad.
        if error > 0.0 && error < group {
            let text = set_cell(text, index, 4, &row[5]);
            return set_cell(&text, index, 6, &0.0_f64.to_string());
        }
    }
    panic!("fixture degenerado: ninguna unidad tiene un error marginal intermedio");
}

/// Mueve la frecuencia realizada **y su error** de forma coherente: la fila
/// queda internamente consistente y lo único que puede delatarla es rehacer
/// `Σ_h q_h x_hi` sobre la matriz publicada.
fn move_realized_marginal(text: &str) -> String {
    let target: f64 = cell(text, 0, 4).parse().expect("objetivo");
    let realized: f64 = cell(text, 0, 5).parse().expect("realizada");
    let moved = if realized > 0.5 {
        realized - 0.25
    } else {
        realized + 0.25
    };
    let error = (moved - target).abs();
    let text = set_cell(text, 0, 5, &moved.to_string());
    set_cell(&text, 0, 6, &error.to_string())
}

/// Mueve la media `r²` **y su error** dentro de la tolerancia del bin: la fila
/// sigue siendo coherente y solo rehacer `D` y `r²` pareja a pareja la delata.
fn move_mean_r2(text: &str) -> String {
    let row = text
        .lines()
        .skip(1)
        .position(|line| line.split('\t').nth(4) == Some("evaluated"))
        .expect("bin evaluado");
    let target: f64 = cell(text, row, 7).parse().expect("objetivo");
    let tolerance: f64 = cell(text, row, 8).parse().expect("tolerancia");
    let mean = target - tolerance / 2.0;
    let error = (mean - target).abs();
    assert!(
        error <= tolerance,
        "el desplazamiento debe caber en la tolerancia"
    );
    let text = set_cell(text, row, 6, &mean.to_string());
    set_cell(&text, row, 9, &error.to_string())
}

/// Lleva la posición de la **última** modificación de la primera copia fuera
/// de su secuencia. Es el único sitio donde la guarda
/// `position >= sequence_length` es alcanzable: las otras dos vistas se
/// comparan contra las modificaciones y morirían antes.
fn push_last_modification_out_of_the_sequence(text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let index = lines
        .iter()
        .position(|line| line.contains("\"record_type\":\"haplotype_copy\""))
        .expect("copia");
    let anchor = "\"position\":";
    let at = lines[index].rfind(anchor).expect("posición") + anchor.len();
    let end = at
        + lines[index][at..]
            .find(|character: char| !character.is_ascii_digit())
            .expect("fin de la posición");
    let position = lines[index][at..end].to_owned();
    // El mismo sitio aparece en las tres vistas con su posición; moverlas las
    // tres deja el registro coherente consigo mismo y solo la cota de la
    // secuencia lo delata. Las posiciones son únicas dentro de una copia y la
    // clave siguiente es siempre `provenance`, de modo que la sustitución no
    // puede acertar el prefijo de otra.
    let from = format!("\"position\":{position},\"provenance\"");
    assert_eq!(lines[index].matches(&from).count(), 3, "las tres vistas");
    lines[index] = lines[index].replace(&from, "\"position\":999999999,\"provenance\"");
    format!("{}\n", lines.join("\n"))
}

/// Duplica un portador de un genotipo heterocigoto y **ajusta sus dosis** para
/// que el registro cuadre consigo mismo.
///
/// Con la guarda de portador repetido en pie, muere por la verdad. Sin ella,
/// la única que lo mata es la igualdad entre lo realizado desde los TSV y lo
/// recontado desde la verdad: ahí es donde esa igualdad tiene dientes.
fn duplicate_one_carrier(text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let index = lines
        .iter()
        .position(|line| {
            if !line.contains("\"record_type\":\"genotype\"") {
                return false;
            }
            let record: serde_json::Value = serde_json::from_str(line).expect("genotipo");
            let carriers = record["carriers"].as_array().expect("portadores");
            carriers.len() == 2 && carriers[0]["allele_index"] != carriers[1]["allele_index"]
        })
        .expect("un genotipo heterocigoto");
    let mut record: serde_json::Value = serde_json::from_str(&lines[index]).expect("genotipo");
    let first = record["carriers"][0].clone();
    let allele_index = first["allele_index"].as_u64().expect("índice") as usize;
    record["carriers"][1] = first;
    let alleles = record["alleles"].as_array().expect("alelos").len();
    record["allele_dosages"] = serde_json::Value::Array(
        (0..alleles)
            .map(|position| {
                serde_json::Value::from(if position == allele_index { 2_u64 } else { 0 })
            })
            .collect(),
    );
    lines[index] = serde_json::to_string(&record).expect("serialización");
    format!("{}\n", lines.join("\n"))
}

/// Cambia el alelo alternativo de un SNP de la primera copia **en sus dos
/// vistas que lo publican** —modificaciones y fragmento vigente—, dejando
/// `f5-sites.tsv` intacto.
///
/// El registro queda internamente coherente, de modo que la comprobación de
/// las tres vistas no lo ve: solo el cruce con los bloques que
/// `f5-founders.tsv` asigna lo delata.
fn relabel_one_copy_snp(text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let index = lines
        .iter()
        .position(|line| line.contains("\"record_type\":\"haplotype_copy\""))
        .expect("copia");
    let anchor = "\"alternate\":\"";
    let at = lines[index].find(anchor).expect("alelo") + anchor.len();
    let alternate = lines[index][at..at + 1].to_owned();
    let event_anchor = "\"event_id\":\"";
    let event_at = lines[index][at..].find(event_anchor).expect("evento") + at + event_anchor.len();
    let event_end = lines[index][event_at..].find('"').expect("cierre") + event_at;
    let site_id = lines[index][event_at..event_end].to_owned();
    let reference_anchor = "\"reference\":\"";
    let reference_at = lines[index][at..]
        .find(reference_anchor)
        .expect("referencia")
        + at
        + reference_anchor.len();
    let reference = lines[index][reference_at..reference_at + 1].to_owned();
    let replacement = other_base(&reference, &alternate);
    let from = format!("\"alternate\":\"{alternate}\",\"event_id\":\"{site_id}\"");
    let to = format!("\"alternate\":\"{replacement}\",\"event_id\":\"{site_id}\"");
    assert_eq!(
        lines[index].matches(&from).count(),
        2,
        "el alelo debe aparecer en las dos vistas que lo publican"
    );
    lines[index] = lines[index].replace(&from, &to);
    format!("{}\n", lines.join("\n"))
}

/// Retira el último genotipo y ajusta el recuento de la cabecera, de modo que
/// el documento sigue cuadrando consigo mismo y lo único que falla es el
/// recuento por locus contra el censo declarado.
fn drop_last_genotype(text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines.pop().expect("genotipo");
    let anchor = "\"genotypes\":";
    let at = lines[0].find(anchor).expect("recuento") + anchor.len();
    let end = at
        + lines[0][at..]
            .find(|character: char| !character.is_ascii_digit())
            .expect("fin del recuento");
    let value: u64 = lines[0][at..end].parse().expect("recuento");
    lines[0] = format!("{}{}{}", &lines[0][..at], value - 1, &lines[0][end..]);
    format!("{}\n", lines.join("\n"))
}

/// Cambia el `HAP_` de la traza en las **tres** vistas de la primera copia,
/// de modo que el registro queda internamente coherente y lo único que falla
/// es el cruce con la fila que `f5-founders.tsv` asignó.
fn retrace_first_copy(text: &str) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let index = lines
        .iter()
        .position(|line| line.contains("\"record_type\":\"haplotype_copy\""))
        .expect("copia");
    let anchor = "\"matrix_source_id\":\"";
    let at = lines[index].find(anchor).expect("procedencia") + anchor.len();
    let end = lines[index][at..].find('"').expect("cierre") + at;
    let original = lines[index][at..end].to_owned();
    let mut bytes = original.clone().into_bytes();
    let last = bytes.len() - 1;
    bytes[last] = if bytes[last] == b'A' { b'B' } else { b'A' };
    let replacement = String::from_utf8(bytes).expect("UTF-8");
    lines[index] = lines[index].replace(&original, &replacement);
    format!("{}\n", lines.join("\n"))
}

/// Sustituye el haplotipo de una fila por el de otra fila **de su misma
/// unidad**: el `HAP_` existe en su tabla propietaria, de modo que lo que se
/// rompe es el `FHA_` y no la búsqueda del rango.
fn swap_haplotype_within_unit(text: &str) -> String {
    let rows = text.lines().count() - 1;
    for left in 0..rows {
        for right in (left + 1)..rows {
            if cell(text, left, 0) == cell(text, right, 0)
                && cell(text, left, 4) == cell(text, right, 4)
                && cell(text, left, 7) != cell(text, right, 7)
            {
                return set_cell(text, left, 7, &cell(text, right, 7));
            }
        }
    }
    panic!("fixture degenerado: ninguna unidad asigna dos filas haplotípicas distintas");
}

/// Cambia la polaridad publicada de la primera fila que no sea la del sitio 0.
fn flip_polarity(text: &str) -> String {
    let mut rows = 0_usize;
    loop {
        let value = cell(text, rows, 3);
        if value == "negative" {
            return set_cell(text, rows, 3, "positive");
        }
        if rows > 0 {
            return set_cell(text, rows, 3, "negative");
        }
        rows += 1;
    }
}

const BYTE_MUTATIONS: &[ByteMutation] = &[
    // --- contrato de bytes ---
    ByteMutation {
        name: "BOM al principio",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| format!("\u{feff}{text}"),
    },
    ByteMutation {
        name: "final de línea CRLF",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| replace_once(text, "\n", "\r\n"),
    },
    ByteMutation {
        name: "sin LF final",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| text.trim_end_matches('\n').to_owned(),
    },
    ByteMutation {
        name: "línea vacía",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| replace_once(text, "\n", "\n\n"),
    },
    ByteMutation {
        name: "comentario",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| replace_once(text, "\n", "\n# nota\n"),
    },
    ByteMutation {
        name: "columna de más",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| replace_once(text, "\n", "\textra\n"),
    },
    ByteMutation {
        name: "cabecera alterada",
        path: LAYOUT_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| replace_once(text, "block_id\t", "blockid\t"),
    },
    ByteMutation {
        name: "celda entrecomillada",
        path: SITES_PATH,
        cause: F5OracleCause::ByteContract,
        apply: |text| {
            let value = cell(text, 0, 5);
            set_cell(text, 0, 5, &format!("\"{value}\""))
        },
    },
    // --- layout ---
    ByteMutation {
        name: "layout con inicio movido",
        path: LAYOUT_PATH,
        cause: F5OracleCause::BlockLayout,
        apply: |text| {
            let start: u64 = cell(text, 0, 2).parse().expect("inicio");
            set_cell(text, 0, 2, &(start + 1).to_string())
        },
    },
    ByteMutation {
        name: "layout con longitud incoherente",
        path: LAYOUT_PATH,
        cause: F5OracleCause::BlockLayout,
        apply: |text| {
            let length: u64 = cell(text, 0, 4).parse().expect("longitud");
            set_cell(text, 0, 4, &(length + 1).to_string())
        },
    },
    ByteMutation {
        name: "layout desordenado",
        path: LAYOUT_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| swap_rows(text, 0, 1),
    },
    ByteMutation {
        name: "layout con BLK_ ajeno",
        path: LAYOUT_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| damage_identifier(text, 0, 0),
    },
    // --- sitios ---
    ByteMutation {
        name: "site_index no consecutivo",
        path: SITES_PATH,
        cause: F5OracleCause::Site,
        apply: |text| set_cell(text, 0, 1, "1"),
    },
    ByteMutation {
        name: "sitios desordenados",
        path: SITES_PATH,
        cause: F5OracleCause::Site,
        apply: |text| swap_rows(text, 0, 1),
    },
    ByteMutation {
        name: "posición del sitio movida",
        path: SITES_PATH,
        cause: F5OracleCause::Site,
        apply: |text| {
            let position: u64 = cell(text, 0, 4).parse().expect("posición");
            set_cell(text, 0, 4, &(position + 1).to_string())
        },
    },
    ByteMutation {
        name: "SITE_ ajeno",
        path: SITES_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| damage_identifier(text, 0, 2),
    },
    ByteMutation {
        name: "alelo alternativo ajeno al sorteo",
        path: SITES_PATH,
        cause: F5OracleCause::Site,
        apply: |text| {
            set_cell(
                text,
                0,
                6,
                &other_base(&cell(text, 0, 5), &cell(text, 0, 6)),
            )
        },
    },
    ByteMutation {
        name: "base de referencia cambiada",
        path: SITES_PATH,
        cause: F5OracleCause::Site,
        apply: |text| set_cell(text, 0, 5, &cell(text, 0, 6)),
    },
    // --- haplotipos: H×S y q ---
    ByteMutation {
        name: "q sin decimal mínimo",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Haplotype,
        apply: |text| set_cell(text, 0, 4, &format!("{}0", cell(text, 0, 4))),
    },
    ByteMutation {
        name: "q ajena al perfil",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Haplotype,
        apply: |text| set_cell(text, 0, 4, "0.25"),
    },
    ByteMutation {
        name: "rango haplotípico repetido",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Haplotype,
        apply: |text| set_cell(text, 1, 3, "0"),
    },
    ByteMutation {
        name: "cadena de alelos truncada",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Haplotype,
        apply: |text| {
            let alleles = cell(text, 0, 5);
            set_cell(text, 0, 5, &alleles[..alleles.len() - 1])
        },
    },
    ByteMutation {
        name: "alelo volteado",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| {
            let alleles = cell(text, 0, 5);
            let mut bytes = alleles.into_bytes();
            bytes[0] = if bytes[0] == b'0' { b'1' } else { b'0' };
            set_cell(text, 0, 5, &String::from_utf8(bytes).expect("UTF-8"))
        },
    },
    ByteMutation {
        name: "HAP_ ajeno",
        path: HAPLOTYPES_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| damage_identifier(text, 0, 2),
    },
    // --- marginales ---
    ByteMutation {
        name: "frecuencia realizada movida",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: |text| set_cell(text, 0, 5, "0.125"),
    },
    ByteMutation {
        name: "frecuencia realizada movida con su error",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: move_realized_marginal,
    },
    ByteMutation {
        name: "objetivo marginal movido",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: |text| set_cell(text, 0, 4, "0.375"),
    },
    ByteMutation {
        name: "objetivo marginal movido con su error y bajo el máximo",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: move_target_marginal,
    },
    ByteMutation {
        name: "NA fuera de un bin",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: |text| set_cell(text, 0, 4, "NA"),
    },
    ByteMutation {
        name: "sitios marginales desordenados",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: |text| swap_rows(text, 0, 1),
    },
    ByteMutation {
        name: "último sitio de una unidad marginal ausente",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Marginal,
        apply: drop_last_site_of_first_unit,
    },
    // --- signo y RNG ---
    ByteMutation {
        name: "polaridad en mayúsculas",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Polarity,
        apply: |text| set_cell(text, 0, 3, "POSITIVE"),
    },
    ByteMutation {
        name: "polaridad volteada",
        path: FREQUENCIES_PATH,
        cause: F5OracleCause::Polarity,
        apply: flip_polarity,
    },
    // --- D y r² ---
    ByteMutation {
        name: "media r² movida",
        path: LD_PATH,
        cause: F5OracleCause::LinkageDisequilibrium,
        apply: |text| set_cell(text, 0, 6, "0.5"),
    },
    ByteMutation {
        name: "media r² movida con su error y dentro de tolerancia",
        path: LD_PATH,
        cause: F5OracleCause::LinkageDisequilibrium,
        apply: move_mean_r2,
    },
    ByteMutation {
        name: "parejas del bin alteradas",
        path: LD_PATH,
        cause: F5OracleCause::LinkageDisequilibrium,
        apply: |text| bump_number_after(text, &format!("\t{}\t", cell(text, 0, 4))),
    },
    ByteMutation {
        name: "estado no aplicable con parejas",
        path: LD_PATH,
        cause: F5OracleCause::LinkageDisequilibrium,
        apply: |text| set_cell(text, 0, 4, "not_applicable"),
    },
    ByteMutation {
        name: "bins desordenados",
        path: LD_PATH,
        cause: F5OracleCause::LinkageDisequilibrium,
        apply: |text| swap_rows(text, 0, 1),
    },
    // --- intentos ---
    ByteMutation {
        name: "sin mejor intento",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::Attempt,
        apply: |text| replace_once(text, "\ttrue\n", "\tfalse\n"),
    },
    ByteMutation {
        name: "dos mejores intentos",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::Attempt,
        apply: |text| replace_once(text, "\tfalse\n", "\ttrue\n"),
    },
    ByteMutation {
        name: "selected_best no booleano",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::Attempt,
        apply: |text| replace_once(text, "\ttrue\n", "\t1\n"),
    },
    ByteMutation {
        name: "más aceptadas que propuestas",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::Attempt,
        apply: |text| {
            let proposals: u64 = cell(text, 0, 3).parse().expect("propuestas");
            set_cell(text, 0, 4, &(proposals + 1).to_string())
        },
    },
    ByteMutation {
        name: "intento fuera del límite",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::ResourceBound,
        apply: |text| set_cell(text, 0, 2, "4096"),
    },
    ByteMutation {
        name: "signos fallidos alterados",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::SignRule,
        apply: |text| {
            let row = text
                .lines()
                .skip(1)
                .position(|line| line.ends_with("\ttrue"))
                .expect("mejor intento");
            let failed: u64 = cell(text, row, 7).parse().expect("signos");
            set_cell(text, row, 7, &(failed + 1).to_string())
        },
    },
    ByteMutation {
        name: "filas repetidas alteradas",
        path: ATTEMPTS_PATH,
        cause: F5OracleCause::Attempt,
        apply: |text| {
            let row = text
                .lines()
                .skip(1)
                .position(|line| line.ends_with("\ttrue"))
                .expect("mejor intento");
            let duplicates: u64 = cell(text, row, 5).parse().expect("duplicados");
            set_cell(text, row, 5, &(duplicates + 1).to_string())
        },
    },
    // --- asignación fundadora ---
    ByteMutation {
        name: "fundadores desordenados",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Assignment,
        apply: |text| swap_rows(text, 0, 1),
    },
    ByteMutation {
        name: "índice de copia cambiado",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| set_cell(text, 0, 3, "1"),
    },
    ByteMutation {
        name: "FCP_ ajeno",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| damage_identifier(text, 0, 5),
    },
    ByteMutation {
        name: "FHA_ ajeno",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Identity,
        apply: |text| damage_identifier(text, 0, 6),
    },
    ByteMutation {
        name: "haplotipo inexistente asignado",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Assignment,
        apply: |text| damage_identifier(text, 0, 7),
    },
    ByteMutation {
        name: "haplotipo de otra unidad asignado",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Assignment,
        apply: |text| {
            let other = cell(text, 1, 7);
            assert_ne!(other, cell(text, 0, 7), "fixture degenerado");
            set_cell(text, 0, 7, &other)
        },
    },
    ByteMutation {
        name: "otra fila haplotípica de la misma unidad",
        path: FOUNDERS_PATH,
        cause: F5OracleCause::Identity,
        apply: swap_haplotype_within_unit,
    },
    // --- proyección de verdad ---
    ByteMutation {
        name: "truth publicado como v1",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| replace_once(text, "\"schema_version\":\"2\"", "\"schema_version\":\"1\""),
    },
    ByteMutation {
        name: "versión de proyección ajena",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            replace_once(
                text,
                "f5-founder-truth-projection-v2",
                "f5-founder-truth-projection-v1",
            )
        },
    },
    ByteMutation {
        name: "clase de proyección ajena",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| replace_once(text, "\"kind\":\"f5_founder\"", "\"kind\":\"f5_diploid\""),
    },
    ByteMutation {
        name: "censo de la cabecera alterado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| bump_number_after(text, "\"individual_count\":"),
    },
    ByteMutation {
        name: "recuento de copias alterado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| bump_number_after(text, "\"counts\":{\"copies\":"),
    },
    ByteMutation {
        name: "recuento de genotipos alterado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| bump_number_after(text, "\"genotypes\":"),
    },
    ByteMutation {
        name: "huella de la referencia alterada",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| replace_after(text, "\"reference_content_sha256\":\"", "a", "z"),
    },
    ByteMutation {
        name: "pertenencia de una copia cambiada",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            replace_after(
                text,
                "\"founder_membership\":{",
                "\"population_id\":\"PA\"",
                "\"population_id\":\"PB\"",
            )
        },
    },
    ByteMutation {
        name: "fase distinta del índice de copia",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| bump_number_after(text, "\"phase\":"),
    },
    ByteMutation {
        name: "copias desordenadas",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
            lines.swap(1, 2);
            format!("{}\n", lines.join("\n"))
        },
    },
    ByteMutation {
        name: "alelo alternativo de una copia cambiado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| rotate_base_after(text, "\"alternate\":\""),
    },
    ByteMutation {
        name: "sitio del locus cambiado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            replace_after(
                text,
                "\"f5_locus\":{",
                "\"site_id\":\"SITE_",
                "\"site_id\":\"SITX_",
            )
        },
    },
    ByteMutation {
        name: "población del locus cambiada",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            replace_after(
                text,
                "\"f5_locus\":{",
                "\"population_id\":\"PA\"",
                "\"population_id\":\"PB\"",
            )
        },
    },
    ByteMutation {
        name: "portador con otro alelo",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| flip_digit_after(text, "\"carriers\":[{\"allele_index\":"),
    },
    ByteMutation {
        name: "portador repetido con sus dosis ajustadas",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: duplicate_one_carrier,
    },
    ByteMutation {
        name: "case_id ajeno",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| replace_after(text, "\"case_id\":\"CASE_", "a", "b"),
    },
    ByteMutation {
        name: "procedencia incoherente entre las tres vistas",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: |text| {
            let anchor = "\"matrix_source_id\":\"HAP_";
            let at = text.find(anchor).expect("procedencia") + anchor.len();
            let mut bytes = text.as_bytes().to_vec();
            bytes[at] = if bytes[at] == b'A' { b'B' } else { b'A' };
            String::from_utf8(bytes).expect("UTF-8")
        },
    },
    ByteMutation {
        name: "una copia entera traza otra fila haplotípica",
        path: TRUTH_PATH,
        cause: F5OracleCause::Assignment,
        apply: retrace_first_copy,
    },
    ByteMutation {
        name: "un SNP de copia con otro alelo en sus dos vistas",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: relabel_one_copy_snp,
    },
    ByteMutation {
        name: "un SNP de copia fuera de su secuencia",
        path: TRUTH_PATH,
        cause: F5OracleCause::Truth,
        apply: push_last_modification_out_of_the_sequence,
    },
    ByteMutation {
        name: "dosis alterada",
        path: TRUTH_PATH,
        cause: F5OracleCause::Man70,
        apply: |text| bump_number_after(text, "\"allele_dosages\":["),
    },
    ByteMutation {
        name: "un genotipo menos con su recuento ajustado",
        path: TRUTH_PATH,
        cause: F5OracleCause::Man70,
        apply: drop_last_genotype,
    },
];

#[test]
fn every_isolated_byte_mutation_dies_of_its_own_cause() {
    let published = publish("byte-mutations", &wide_fixture());
    let mut detected = Vec::new();
    for mutation in BYTE_MUTATIONS {
        let mut staged = Staged::new(&published, "byte-mutation");
        staged.audit().expect("el paquete íntegro es válido");
        let original = staged.text(mutation.path);
        let corrupted = (mutation.apply)(&original);
        assert_ne!(
            corrupted, original,
            "{}: la mutación no cambió ningún byte",
            mutation.name
        );
        // El enlace se rehace con los bytes mutados: así la corrupción se juzga
        // por su semántica y no por la huella, que la delataría siempre.
        staged.rewrite(mutation.path, &corrupted);
        let cause = staged
            .audit()
            .err()
            .unwrap_or_else(|| panic!("«{}» pasó inadvertida", mutation.name));
        assert_eq!(
            cause, mutation.cause,
            "«{}» murió por {cause:?} y le corresponde {:?}",
            mutation.name, mutation.cause
        );
        detected.push(mutation.name);
    }
    assert_eq!(detected.len(), BYTE_MUTATIONS.len());
}

/// El enlace es la otra mitad: los mismos bytes con una huella o un tamaño
/// declarados que no son los suyos.
#[test]
fn a_link_that_does_not_describe_its_bytes_is_refused() {
    let published = publish("links", &wide_fixture());
    for path in [LAYOUT_PATH, FOUNDERS_PATH] {
        let mut staged = Staged::new(&published, "link-mutation");
        let text = staged.text(path);
        fs::write(staged.root.join(path), text).expect("reescritura");
        let link = staged
            .declaration
            .artifacts
            .iter_mut()
            .find(|link| link.path == path)
            .expect("enlace");
        link.size_bytes += 1;
        assert_eq!(staged.audit(), Err(F5OracleCause::Link), "{path}");
    }
    let mut staged = Staged::new(&published, "link-digest");
    staged.declaration.truth.sha256 = sha256(b"otra cosa");
    assert_eq!(staged.audit(), Err(F5OracleCause::Link));
    let mut staged = Staged::new(&published, "link-id");
    staged.declaration.artifacts[0].artifact_id = "f5-01-block-layout-v2".to_owned();
    assert_eq!(staged.audit(), Err(F5OracleCause::Link));
    // Un byte de más en un artefacto, con el enlace intacto, también muere.
    let staged = Staged::new(&published, "link-byte");
    let text = staged.text(SITES_PATH);
    fs::write(staged.root.join(SITES_PATH), format!("{text}\n")).expect("reescritura");
    assert_eq!(staged.audit(), Err(F5OracleCause::Link));
}

#[test]
fn a_missing_artifact_is_refused() {
    let published = publish("missing", &wide_fixture());
    for path in [LAYOUT_PATH, SITES_PATH, FOUNDERS_PATH, TRUTH_PATH] {
        let staged = Staged::new(&published, "missing-artifact");
        fs::remove_file(staged.root.join(path)).expect("artefacto retirado");
        assert_eq!(
            staged.audit(),
            Err(F5OracleCause::ArtifactMissing),
            "{path}"
        );
    }
}

// ---------------------------------------------------------------------------
// Mutación aislada de la declaración
// ---------------------------------------------------------------------------

type Perturbation = fn(&mut F5PackageDeclaration);

struct DeclarationMutation {
    name: &'static str,
    cause: F5OracleCause,
    apply: Perturbation,
}

const DECLARATION_MUTATIONS: &[DeclarationMutation] = &[
    // --- semilla y catálogos ---
    DeclarationMutation {
        name: "semilla truncada",
        cause: F5OracleCause::Seed,
        apply: |declaration| declaration.seed.truncate(63),
    },
    DeclarationMutation {
        name: "semilla en mayúsculas",
        cause: F5OracleCause::Seed,
        apply: |declaration| declaration.seed = declaration.seed.to_uppercase(),
    },
    DeclarationMutation {
        name: "otra semilla raíz",
        cause: F5OracleCause::Identity,
        apply: |declaration| declaration.seed = "0".repeat(64),
    },
    DeclarationMutation {
        name: "catálogo de identidades ajeno",
        cause: F5OracleCause::Randomness,
        apply: |declaration| declaration.id_catalog_id = "id-catalog-v3".to_owned(),
    },
    DeclarationMutation {
        name: "catálogo RNG ajeno",
        cause: F5OracleCause::Randomness,
        // OJO: fija el literal de la versión 2 y se prueba con el fixture ancho, que
        // no declara distribución de recuentos. Si alguien añadiera a esta tabla un
        // fixture con distribución, el literal sería el correcto y esta mutación
        // dejaría de discriminar en silencio.
        apply: |declaration| declaration.rng_catalog_id = "f5-rng-catalog-v2".to_owned(),
    },
    // --- identidad de la ejecución ---
    DeclarationMutation {
        name: "otra ejecución",
        cause: F5OracleCause::Identity,
        apply: |declaration| {
            declaration.execution_id = "RUN_BQWGL4DQ5HJMZYWT3U4EDNLTJ4".to_owned();
        },
    },
    DeclarationMutation {
        name: "otra huella de referencia",
        cause: F5OracleCause::Truth,
        apply: |declaration| declaration.reference_sha256 = "0".repeat(64),
    },
    DeclarationMutation {
        name: "otro perfil de matriz",
        cause: F5OracleCause::Truth,
        apply: |declaration| declaration.profile_id = "otro-perfil".to_owned(),
    },
    DeclarationMutation {
        name: "subpoblaciones desordenadas",
        cause: F5OracleCause::Assignment,
        apply: |declaration| declaration.subpopulations.reverse(),
    },
    DeclarationMutation {
        name: "ploidía cero",
        cause: F5OracleCause::Assignment,
        apply: |declaration| declaration.ploidy = 0,
    },
    // --- DTC-049 ---
    DeclarationMutation {
        name: "auditorías DTC-049 desordenadas",
        cause: F5OracleCause::Normalization,
        apply: |declaration| declaration.normalizations.swap(0, 1),
    },
    DeclarationMutation {
        name: "una auditoría DTC-049 ausente",
        cause: F5OracleCause::Normalization,
        apply: |declaration| {
            declaration.normalizations.pop();
        },
    },
    DeclarationMutation {
        name: "pesos efectivos ajenos a su auditoría",
        cause: F5OracleCause::Normalization,
        apply: |declaration| {
            declaration.haplotype_weights = vec![0.75, 0.25];
        },
    },
    // --- modo, cuota y tolerancia ---
    DeclarationMutation {
        name: "modo efectivo degradado",
        cause: F5OracleCause::Sampling,
        apply: |declaration| {
            let row = declaration
                .sampling
                .iter_mut()
                .find(|row| row.effective_mode == F5DeclaredMode::Controlled)
                .expect("unidad controlada");
            row.requested_mode = F5DeclaredMode::Probabilistic;
        },
    },
    DeclarationMutation {
        name: "tolerancia en una unidad probabilística",
        cause: F5OracleCause::Sampling,
        apply: |declaration| {
            let row = declaration
                .sampling
                .iter_mut()
                .find(|row| row.effective_mode == F5DeclaredMode::Probabilistic)
                .expect("unidad probabilística");
            row.controlled_max_abs_error_effective = Some(0.1);
        },
    },
    DeclarationMutation {
        name: "tolerancia controlada por encima de 0.5/C",
        cause: F5OracleCause::Sampling,
        apply: |declaration| {
            let row = declaration
                .sampling
                .iter_mut()
                .find(|row| row.effective_mode == F5DeclaredMode::Controlled)
                .expect("unidad controlada");
            row.controlled_max_abs_error_declared = Some(0.75);
            row.controlled_max_abs_error_effective = Some(0.75);
        },
    },
    DeclarationMutation {
        name: "tolerancia declarada distinta de la efectiva",
        cause: F5OracleCause::Sampling,
        apply: |declaration| {
            let row = declaration
                .sampling
                .iter_mut()
                .find(|row| row.effective_mode == F5DeclaredMode::Controlled)
                .expect("unidad controlada");
            row.controlled_max_abs_error_declared = Some(0.0);
        },
    },
    DeclarationMutation {
        name: "una unidad sin fila de muestreo",
        cause: F5OracleCause::Sampling,
        apply: |declaration| {
            declaration.sampling.pop();
        },
    },
    // --- F ---
    DeclarationMutation {
        name: "F realizado alterado",
        cause: F5OracleCause::Inbreeding,
        apply: |declaration| {
            let row = declaration
                .f_realized
                .iter_mut()
                .find(|row| row.value.is_some())
                .expect("F realizado evaluado");
            row.value = row.value.map(|value| value + 0.25);
        },
    },
    DeclarationMutation {
        name: "F realizado declarado no aplicable",
        cause: F5OracleCause::Inbreeding,
        apply: |declaration| {
            let row = declaration
                .f_realized
                .iter_mut()
                .find(|row| row.value.is_some())
                .expect("F realizado evaluado");
            row.status = "not_applicable".to_owned();
            row.value = None;
        },
    },
    DeclarationMutation {
        name: "objetivo de F ajeno a su subpoblación",
        cause: F5OracleCause::Inbreeding,
        apply: |declaration| {
            declaration.f_realized[0].target_f = Some(0.5);
        },
    },
    DeclarationMutation {
        name: "F sin declarar en una subpoblación diploide",
        cause: F5OracleCause::Inbreeding,
        apply: |declaration| declaration.subpopulations[0].inbreeding_f = None,
    },
    DeclarationMutation {
        name: "F realizado desordenado",
        cause: F5OracleCause::Inbreeding,
        apply: |declaration| declaration.f_realized.reverse(),
    },
    // --- cotas de recurso ---
    DeclarationMutation {
        name: "bloques sellados de más",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.block_count += 1,
    },
    DeclarationMutation {
        name: "cota de sitios por bloque reducida",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.site_bound_per_block = 1,
    },
    DeclarationMutation {
        name: "cota de filas TSV reducida",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.tsv_rows_bound = 1,
    },
    DeclarationMutation {
        name: "cota de registros JSON reducida",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.json_rows_bound = 1,
    },
    DeclarationMutation {
        name: "presupuesto de bytes reducido",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.output_bytes = 1,
    },
    DeclarationMutation {
        name: "presupuesto por encima de su límite",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| {
            declaration.bounds.output_bytes = declaration.bounds.output_limit_bytes + 1;
        },
    },
    DeclarationMutation {
        name: "límite de intentos reducido",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.max_haplotype_attempts = 1,
    },
    DeclarationMutation {
        name: "límite de propuestas reducido",
        cause: F5OracleCause::ResourceBound,
        apply: |declaration| declaration.bounds.max_swap_proposals = 0,
    },
];

#[test]
fn every_isolated_declaration_mutation_dies_of_its_own_cause() {
    let published = publish("declaration-mutations", &wide_fixture());
    for mutation in DECLARATION_MUTATIONS {
        let mut staged = Staged::new(&published, "declaration-mutation");
        staged.audit().expect("el paquete íntegro es válido");
        let original = staged.declaration.clone();
        (mutation.apply)(&mut staged.declaration);
        assert_ne!(
            staged.declaration, original,
            "{}: la mutación no cambió la declaración",
            mutation.name
        );
        let cause = staged
            .audit()
            .err()
            .unwrap_or_else(|| panic!("«{}» pasó inadvertida", mutation.name));
        assert_eq!(
            cause, mutation.cause,
            "«{}» murió por {cause:?} y le corresponde {:?}",
            mutation.name, mutation.cause
        );
    }
}

// ---------------------------------------------------------------------------
// Ámbitos de configuración
// ---------------------------------------------------------------------------

/// Publica y audita un escenario entero, devolviendo sus resúmenes MAN-70.
fn accepted(label: &str, fixture: &Fixture<'_>) -> Vec<(F5GenotypeModel, Vec<u64>, Vec<f64>, u8)> {
    let published = publish(label, fixture);
    let staged = Staged::new(&published, label);
    let report = audit_f5_package(&staged.root, &staged.declaration)
        .unwrap_or_else(|rejection| panic!("{label}: {}", rejection.diagnostic().render_human()));
    report
        .initialization_summaries()
        .iter()
        .map(|summary| {
            (
                summary.model(),
                summary.recounted_genotype_counts().to_vec(),
                summary.expected_genotype_probabilities().to_vec(),
                summary.ploidy(),
            )
        })
        .collect()
}

/// Ploidías 1, 2 y 3: el número de dosis por locus es siempre `P+1` y el
/// recuento cuadra con el censo.
#[test]
fn the_oracle_accepts_every_covered_ploidy() {
    for ploidy in [1_u64, 2, 3] {
        let fixture = Fixture {
            ploidy,
            subpopulations: vec![Subpopulation::new("P1", 2)],
            ..Fixture::default()
        };
        let summaries = accepted(&format!("ploidy-{ploidy}"), &fixture);
        assert!(!summaries.is_empty(), "ploidía {ploidy}");
        for (model, counts, probabilities, published_ploidy) in &summaries {
            assert_eq!(u64::from(*published_ploidy), ploidy);
            assert_eq!(counts.len(), ploidy as usize + 1);
            assert_eq!(probabilities.len(), ploidy as usize + 1);
            assert_eq!(counts.iter().sum::<u64>(), 2);
            assert_eq!(*model, F5GenotypeModel::Hwe);
        }
    }
}

/// `F=0` es HWE y `F=1` es el modelo diploide con F: el oráculo distingue el
/// modelo por la declaración, no por el resultado.
#[test]
fn the_two_extremes_of_f_choose_their_own_model() {
    let hwe = accepted(
        "f-zero",
        &Fixture {
            scenario_inbreeding: Some("0.0"),
            subpopulations: vec![Subpopulation::new("P1", 2)],
            ..Fixture::default()
        },
    );
    assert!(hwe.iter().all(|(model, ..)| *model == F5GenotypeModel::Hwe));
    let inbred = accepted(
        "f-one",
        &Fixture {
            scenario_inbreeding: Some("1.0"),
            subpopulations: vec![Subpopulation::new("P1", 2)],
            ..Fixture::default()
        },
    );
    assert!(
        inbred
            .iter()
            .all(|(model, ..)| *model == F5GenotypeModel::DiploidF)
    );
    // Con `F=1` las dos copias son idénticas por descendencia: ningún locus
    // publica heterocigotos y el modelo no les da probabilidad.
    for (_, counts, probabilities, _) in &inbred {
        assert_eq!(counts[1], 0, "{counts:?}");
        assert_eq!(probabilities[1], 0.0, "{probabilities:?}");
    }
}

/// Fundadores aportados por identificador y derivados de clave publican el
/// mismo contrato.
#[test]
fn provided_and_derived_founder_identifiers_are_both_accepted() {
    for (label, subpopulation) in [
        (
            "provided",
            Subpopulation::new("P1", 2).founders(&["zeta", "alfa"]),
        ),
        ("derived", Subpopulation::new("P1", 2).keys()),
    ] {
        let summaries = accepted(
            label,
            &Fixture {
                subpopulations: vec![subpopulation],
                ..Fixture::default()
            },
        );
        assert!(!summaries.is_empty(), "{label}");
    }
}

/// Bins `evaluated` y `not_applicable` en la misma ejecución.
#[test]
fn both_ld_states_pass_the_oracle() {
    let published = publish("sparse", &sparse_fixture());
    let staged = Staged::new(&published, "sparse-stage");
    audit_f5_package(&staged.root, &staged.declaration).expect("paquete con bins no aplicables");
    let text = staged.text("outputs/f5-ld-evaluation.tsv");
    assert!(text.contains("\tevaluated\t"), "{text}");
    assert!(text.contains("\tnot_applicable\t"), "{text}");
    assert!(text.contains("\tNA\t"), "{text}");
}

/// Cuatro pesos distintos: la columna `q` no es degenerada y el oráculo la
/// contrasta contra el perfil efectivo.
#[test]
fn a_dyadic_profile_publishes_four_distinct_weights() {
    let published = publish("dyadic", &dyadic_fixture());
    let staged = Staged::new(&published, "dyadic-stage");
    audit_f5_package(&staged.root, &staged.declaration).expect("perfil diádico");
    let text = staged.text("outputs/f5-haplotypes.tsv");
    for weight in ["0.5", "0.25", "0.125"] {
        assert!(text.contains(&format!("\t{weight}\t")), "{text}");
    }
}

/// Una cuota controlada que su tolerancia efectiva no sostiene se rechaza por
/// muestreo, no por cualquier otra causa.
#[test]
fn a_controlled_quota_outside_its_tolerance_is_refused() {
    let fixture = Fixture {
        subpopulations: vec![Subpopulation::new("P1", 1).sampling("controlled")],
        weights: vec!["0.5", "0.25", "0.125", "0.125"],
        block_length: 3,
        bins: vec![(1, 2, 0.25, 0.05)],
        max_haplotype_attempts: 512,
        max_swap_proposals: 2048,
        ..Fixture::default()
    };
    let published = publish("quota", &fixture);
    let mut staged = Staged::new(&published, "quota-stage");
    audit_f5_package(&staged.root, &staged.declaration).expect("cuota dentro de su tolerancia");
    // `C=2` y la tolerancia efectiva es `0.5/C=0.25`: con `0.1` la cuota
    // realizada del segundo rango deja de caber.
    for row in &mut staged.declaration.sampling {
        assert_eq!(row.effective_mode, F5DeclaredMode::Controlled);
        row.controlled_max_abs_error_declared = Some(0.1);
        row.controlled_max_abs_error_effective = Some(0.1);
    }
    assert_eq!(staged.audit(), Err(F5OracleCause::Sampling));
}

/// Una secuencia estéril no aporta ninguna copia ni ningún genotipo: el
/// oráculo no espera una copia por secuencia retenida.
#[test]
fn a_barren_sequence_contributes_nothing() {
    let published = publish("barren", &wide_fixture());
    let staged = Staged::new(&published, "barren-stage");
    let report = audit_f5_package(&staged.root, &staged.declaration).expect("paquete válido");
    let founders = staged.text("outputs/f5-founders.tsv");
    assert!(!founders.contains("barren1"), "{founders}");
    // Dos subpoblaciones, dos secuencias pobladas, ploidía 2 y censos 2 y 1.
    assert_eq!(report.copies(), (2 + 1) * 2 * 2);
}

// ---------------------------------------------------------------------------
// Pico real del oráculo, medido con asignador contador
// ---------------------------------------------------------------------------
//
// Gemelo del arnés de `tests/f5_artifacts.rs`, que vigila lo que el escritor
// asigna. Aquí se vigila lo que el **validador** asigna: un oráculo que
// materializase el paquete entero para juzgarlo tendría el mismo defecto que
// F5.4.1 tuvo al materializar los registros JSON.

// ---------------------------------------------------------------------------
// Pico real del escritor, medido con asignador contador
// ---------------------------------------------------------------------------
//
// Gemelo de `the_retained_repository_does_not_grow_with_the_block_count` de
// `tests/f5_founders.rs`, que vigila lo que F5.3 **retiene**. Aquí se vigila
// lo que F5.4.1 **asigna mientras escribe**, que la relación de memoria de
// DTC-089 no contabilizaba: `truth_bound` acota bytes de salida y
// `final_formula_peak` no reserva ni un byte por copia serializada.
//
// El asignador solo cuenta el hilo que mide, de modo que las demás pruebas
// del binario —que corren en paralelo— no contaminan la cifra. Los tres
// contadores son `Cell` de inicialización constante y sin `Drop`: leerlos
// desde `alloc`/`dealloc` no asigna ni registra destructores.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

thread_local! {
    static TRACKING: Cell<bool> = const { Cell::new(false) };
    static LIVE: Cell<i64> = const { Cell::new(0) };
    static PEAK: Cell<i64> = const { Cell::new(0) };
}

fn note(delta: i64) {
    if TRACKING.try_with(Cell::get).unwrap_or(false) {
        let live = LIVE.with(|cell| {
            let value = cell.get() + delta;
            cell.set(value);
            value
        });
        PEAK.with(|cell| {
            if live > cell.get() {
                cell.set(live);
            }
        });
    }
}

struct CountingAllocator;

// SAFETY: cada método delega en `System`, que satisface el contrato de
// `GlobalAlloc`, y solo añade un contador de enteros que no toca el puntero
// devuelto ni la memoria asignada.
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let pointer = unsafe { System.alloc(layout) };
        if !pointer.is_null() {
            note(layout.size() as i64);
        }
        pointer
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let pointer = unsafe { System.alloc_zeroed(layout) };
        if !pointer.is_null() {
            note(layout.size() as i64);
        }
        pointer
    }
    unsafe fn dealloc(&self, pointer: *mut u8, layout: Layout) {
        note(-(layout.size() as i64));
        unsafe { System.dealloc(pointer, layout) };
    }
    unsafe fn realloc(&self, pointer: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let next = unsafe { System.realloc(pointer, layout, new_size) };
        if !next.is_null() {
            note(new_size as i64 - layout.size() as i64);
        }
        next
    }
}

#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;

/// Ejecuta `body` y devuelve su resultado con el pico de bytes vivos que
/// asignó **este** hilo mientras duraba.
fn peak_bytes<T>(body: impl FnOnce() -> T) -> (T, u64) {
    LIVE.with(|cell| cell.set(0));
    PEAK.with(|cell| cell.set(0));
    TRACKING.with(|cell| cell.set(true));
    let value = body();
    TRACKING.with(|cell| cell.set(false));
    let peak = PEAK.with(Cell::get);
    (value, u64::try_from(peak).unwrap_or_default())
}

/// Holgura por byte del registro que el lector tiene en vuelo.
///
/// La razón exceso/registro converge: vale 4,56 con `B=8`, 7,67 con `B=32` y
/// 8,48 con `B=128`, que es ya la asíntota del árbol `serde_json::Value` con
/// `arbitrary_precision`. Diez deja margen sin dejar pasar una regresión que
/// la llevara a doce.
const ORACLE_RECORD_ALLOWANCE: u64 = 10;

/// El pico del oráculo cabe en el presupuesto sellado **más** un múltiplo del
/// registro que tiene en vuelo, y ese múltiplo no crece.
///
/// El oráculo retiene lo mismo que el productor —geometría, matrices
/// ganadoras en bits, un rango por asiento y un vector de dosis por locus— más
/// el índice de sitios por copia que el recuento MAN-70 necesita para resolver
/// portadores sin abrir ningún TSV. Todo eso son términos que
/// `f5-resource-accounting-v9` ya concede a las mismas dimensiones.
///
/// Lo que **no** cabe en `working_memory_bytes` es el registro
/// `haplotype_copy` que el lector parsea: el escritor lo emite por flujo y la
/// fórmula lo contabiliza en `output_bytes` a través de `truth_bound`, de modo
/// que un lector que deba interpretarlo necesita materializarlo una vez.
///
/// **El exceso crece linealmente con `B`**, porque una copia cubre los bloques
/// de su secuencia; lo que lo salva es que el registro más largo crece también
/// linealmente, de modo que la razón entre ambos converge. No es el defecto de
/// F5.4.1 —allí el pico crecía con el **número** de registros, no con su
/// tamaño—, pero decir «acotado por el registro más largo, no por el paquete»
/// sin más sería engañoso: lo acotado es la razón, y por eso la prueba la
/// mide en tres tamaños y la afirma.
#[test]
fn the_oracle_peak_keeps_a_bounded_ratio_to_the_record_it_holds() {
    for blocks in [8_u64, 32, 128] {
        let fixture = Fixture {
            block_count: blocks,
            slack: 2,
            ..Fixture::default()
        };
        let published = publish(&format!("oracle-peak-{blocks}"), &fixture);
        let sealed_peak = published.chain.sealed.working_memory_bytes();
        let staged = Staged::new(&published, &format!("oracle-peak-stage-{blocks}"));
        let longest = staged
            .text("outputs/truth.jsonl")
            .lines()
            .map(str::len)
            .max()
            .expect("registro") as u64;
        let (report, peak) = peak_bytes(|| audit_f5_package(&staged.root, &staged.declaration));
        report.expect("paquete válido");
        let excess = peak.saturating_sub(sealed_peak);
        assert!(
            excess <= ORACLE_RECORD_ALLOWANCE * longest,
            "B={blocks}: el oráculo excede el sellado en {excess} bytes con un registro de \
             {longest}, razón {:.2} por encima de {ORACLE_RECORD_ALLOWANCE}",
            excess as f64 / longest as f64
        );
    }

    // Multiplicar por dieciséis los genotipos no puede multiplicar el pico: lo
    // que crece es un rango por asiento y un índice de sitios por copia, no el
    // paquete. La misma razón vale, y además el pico no llega ni a duplicarse.
    let mut census_peaks = Vec::new();
    for census in [1_u64, 16] {
        let fixture = Fixture {
            block_count: 8,
            slack: 2,
            subpopulations: vec![Subpopulation::new("P1", census)],
            ..Fixture::default()
        };
        let published = publish(&format!("oracle-census-{census}"), &fixture);
        let sealed_peak = published.chain.sealed.working_memory_bytes();
        let staged = Staged::new(&published, &format!("oracle-census-stage-{census}"));
        let longest = staged
            .text("outputs/truth.jsonl")
            .lines()
            .map(str::len)
            .max()
            .expect("registro") as u64;
        let (report, peak) = peak_bytes(|| audit_f5_package(&staged.root, &staged.declaration));
        let genotypes = report.expect("paquete válido").genotypes();
        assert!(
            peak.saturating_sub(sealed_peak) <= ORACLE_RECORD_ALLOWANCE * longest,
            "censo={census}: el oráculo pica {peak} bytes sobre {sealed_peak} sellados"
        );
        census_peaks.push((genotypes, peak));
    }
    let (small_genotypes, small_peak) = census_peaks[0];
    let (large_genotypes, large_peak) = census_peaks[1];
    assert_eq!(large_genotypes, small_genotypes * 16);
    assert!(
        large_peak < 2 * small_peak,
        "dieciséis veces los genotipos ({small_genotypes} a {large_genotypes}) \
         llevaron el pico de {small_peak} a {large_peak}"
    );
}

// ---------------------------------------------------------------------------
// Sustitución coherente del alelo alternativo
// ---------------------------------------------------------------------------

/// `case_id` de DTC-061, reimplementado aquí para poder rehacerlo tras mover
/// el alelo alternativo de un locus.
fn oracle_case_id(
    population_id: &str,
    individual_id: &str,
    sequence_id: &str,
    position_1based: u64,
    alternate: char,
) -> String {
    let mut hasher = Sha256::new();
    for value in [
        population_id,
        individual_id,
        sequence_id,
        &position_1based.to_string(),
        &format!("REF,SNP:{alternate}"),
    ] {
        hasher.update(value.as_bytes());
        hasher.update([0]);
    }
    format!("CASE_{}", &format!("{:x}", hasher.finalize())[..59])
}

/// Sustituye el ALT de un sitio en **todas** sus vistas: la columna de
/// `f5-sites.tsv`, las modificaciones y el fragmento vigente de cada copia que
/// lo lleva, el `f5_locus`, el alelo tipado de cada genotipo y su `case_id`.
///
/// Es la reproducción literal del hallazgo bloqueante de la revisión: antes de
/// rederivar el ALT desde `site_alt`, el paquete resultante era **aceptado**,
/// y la verdad fundadora afirmaba que los individuos portan una base que el
/// contrato no sortea.
fn substitute_alternate_base(staged: &mut Staged) -> (String, String) {
    let sites = staged.text(SITES_PATH);
    let site_id = cell(&sites, 0, 2);
    let reference = cell(&sites, 0, 5);
    let alternate = cell(&sites, 0, 6);
    let replacement = other_base(&reference, &alternate);
    staged.rewrite(SITES_PATH, &set_cell(&sites, 0, 6, &replacement));

    let new_base = replacement.chars().next().expect("base");
    let truth = staged.text(TRUTH_PATH);
    let mut lines = Vec::with_capacity(truth.lines().count());
    for line in truth.lines() {
        if line.contains("\"record_type\":\"haplotype_copy\"") {
            // Las dos vistas que publican el alelo lo escriben pegado a su
            // `event_id`; el historial no lo publica.
            lines.push(line.replace(
                &format!("\"alternate\":\"{alternate}\",\"event_id\":\"{site_id}\""),
                &format!("\"alternate\":\"{replacement}\",\"event_id\":\"{site_id}\""),
            ));
            continue;
        }
        if !line.contains(&format!("\"site_id\":\"{site_id}\"")) {
            lines.push(line.to_owned());
            continue;
        }
        let mut record: serde_json::Value = serde_json::from_str(line).expect("genotipo");
        let object = record.as_object_mut().expect("objeto");
        let population_id = object["f5_locus"]["population_id"]
            .as_str()
            .expect("población")
            .to_owned();
        let individual_id = object["individual_id"]
            .as_str()
            .expect("individuo")
            .to_owned();
        let sequence_id = object["locus"]["sequence_id"]
            .as_str()
            .expect("secuencia")
            .to_owned();
        let start = object["locus"]["start"].as_u64().expect("inicio");
        object["f5_locus"]["alt"] = serde_json::Value::String(replacement.clone());
        for allele in object["alleles"].as_array_mut().expect("alelos") {
            if allele["kind"] == "snp" {
                allele["base"] = serde_json::Value::String(replacement.clone());
            }
        }
        object["case_id"] = serde_json::Value::String(oracle_case_id(
            &population_id,
            &individual_id,
            &sequence_id,
            start + 1,
            new_base,
        ));
        lines.push(serde_json::to_string(&record).expect("serialización"));
    }
    staged.rewrite(TRUTH_PATH, &format!("{}\n", lines.join("\n")));
    (alternate, replacement)
}

/// El paquete coherente debe seguir siendo válido tras un viaje de ida y
/// vuelta por `serde_json`: si no lo fuera, la mutación siguiente estaría
/// midiendo el serializador y no el contrato.
#[test]
fn a_genotype_record_round_trips_through_serde_json_byte_for_byte() {
    let published = publish("roundtrip", &wide_fixture());
    let staged = Staged::new(&published, "roundtrip-stage");
    let truth = staged.text(TRUTH_PATH);
    let mut seen = 0_usize;
    for line in truth
        .lines()
        .filter(|line| line.contains("\"record_type\":\"genotype\""))
    {
        let record: serde_json::Value = serde_json::from_str(line).expect("genotipo");
        assert_eq!(serde_json::to_string(&record).expect("serialización"), line);
        seen += 1;
    }
    assert!(seen > 0);
}

/// Un alelo alternativo sustituido **de forma coherente en todas sus vistas**
/// muere por el sitio: es el sorteo `site_alt` quien lo fija, y el oráculo lo
/// rederiva desde `scenario_id`, `block_id` y `site_id`.
#[test]
fn a_coherently_substituted_alternate_base_is_refused() {
    let published = publish("alt-substitution", &wide_fixture());
    let mut staged = Staged::new(&published, "alt-substitution-stage");
    staged.audit().expect("el paquete íntegro es válido");
    let (original, replacement) = substitute_alternate_base(&mut staged);
    assert_ne!(original, replacement);
    // El paquete mutado es internamente coherente: sus ocho ficheros y sus dos
    // enlaces se sostienen entre sí, y solo la rederivación del sorteo lo
    // delata.
    assert_eq!(staged.audit(), Err(F5OracleCause::Site));
}

// ---------------------------------------------------------------------------
// Guardas que solo son alcanzables por su propia frontera
// ---------------------------------------------------------------------------

/// La cota `position < sequence_length` de una copia no la alcanza
/// `audit_f5_package` —el cruce con `f5-sites.tsv` mata antes cualquier
/// posición movida—, pero sí la frontera pública del recuento, que no abre
/// ningún TSV. Ahí es donde tiene que estar y donde se prueba.
#[test]
fn a_copy_snp_outside_its_sequence_is_refused_by_the_recount() {
    let published = publish("outside", &wide_fixture());
    let directory = TempDir::new("outside-alone");
    let truth = directory.path().join("truth.jsonl");
    fs::write(&truth, published.bytes("outputs/truth.jsonl")).expect("copia");
    recount_f5_man70(&truth).expect("la verdad íntegra se reconta");
    let moved =
        push_last_modification_out_of_the_sequence(&fs::read_to_string(&truth).expect("verdad"));
    fs::write(&truth, moved).expect("verdad movida");
    let rejection = recount_f5_man70(&truth).expect_err("un SNP fuera de su secuencia");
    assert_eq!(rejection.cause(), F5OracleCause::Truth);
    assert!(
        rejection
            .diagnostic()
            .render_human()
            .contains("fuera de su secuencia"),
        "{}",
        rejection.diagnostic().render_human()
    );
}

/// Un bin publicado cuyo error excede su tolerancia se rechaza.
///
/// Es el criterio de aceptación de DTC-089 y solo es alcanzable moviendo a la
/// vez la tolerancia declarada y la columna publicada: cualquier mutación que
/// suba el error muere antes contra la recomputación de `r²`.
#[test]
fn a_bin_whose_error_exceeds_its_tolerance_is_refused() {
    let published = publish("tolerance", &dyadic_fixture());
    let mut staged = Staged::new(&published, "tolerance-stage");
    staged.audit().expect("el paquete íntegro es válido");
    let text = staged.text(LD_PATH);
    let row = text
        .lines()
        .skip(1)
        .position(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            fields[4] == "evaluated" && fields[9].parse::<f64>().is_ok_and(|error| error > 0.0)
        })
        .expect("un bin evaluado con error positivo");
    let error: f64 = cell(&text, row, 9).parse().expect("error");
    let tightened = error / 2.0;
    staged.rewrite(LD_PATH, &set_cell(&text, row, 8, &tightened.to_string()));
    // La declaración acompaña a la columna: el perfil pasa a exigir esa misma
    // tolerancia, de modo que la fila es coherente y lo único que falla es el
    // criterio de aceptación.
    let start: u64 = cell(&text, row, 2).parse().expect("inicio");
    for bin in &mut staged.declaration.ld_bins {
        if bin.distance_start_bp == start {
            bin.max_abs_error = tightened;
        }
    }
    assert_eq!(staged.audit(), Err(F5OracleCause::LinkageDisequilibrium));
}

/// Los dos catálogos RNG publicados tienen las decisiones que el oráculo
/// exige.
///
/// `validate_rng_catalog` cerraba con `seen == 0`, de modo que un catálogo
/// recortado a una fila dejaba al oráculo autovalidándose contra una sola
/// decisión mientras su reparto —las rederivadas y las creídas— seguía escrito
/// sobre doce. Las constantes y los ficheros se contrastan aquí: si alguien
/// añade o quita una fila sin tocar la cifra, esto muere.
#[test]
fn the_published_rng_catalogues_have_the_decisions_the_oracle_demands() {
    const V1: &str = include_str!("../catalogs/f5-rng-catalog-v1.tsv");
    const V2: &str = include_str!("../catalogs/f5-rng-catalog-v2.tsv");
    let rows = |catalog: &str| {
        catalog
            .lines()
            .filter(|line| {
                !line.is_empty() && !line.starts_with('#') && !line.starts_with("decision")
            })
            .count()
    };
    assert_eq!(rows(V1), F5_RNG_CATALOG_DECISIONS);
    // 14 y 15 desde el 05/11/2026: las filas `site_class` y
    // `site_indel_shape` de los sitios indel (DTC-107, DP-IND-10 (a)).
    assert_eq!(F5_RNG_CATALOG_DECISIONS, 14);
    assert_eq!(rows(V2), F5_RNG_CATALOG_V2_DECISIONS);
    assert_eq!(F5_RNG_CATALOG_V2_DECISIONS, 15);
}

// ---------------------------------------------------------------------------
// Corpus de corrupciones del documento de verdad, **con motivo exacto**
//
// `recount_f5_man70` es la frontera pública que lee `outputs/truth.jsonl` sin
// abrir ningún otro artefacto: es el único sitio desde el que se pueden
// ejercitar las guardas del lector de la verdad sin que el cruce con los TSV
// mate antes la corrupción.
//
// Cada fila fija el **motivo exacto**. Fijar solo la causa tipada no bastaría:
// casi todos estos rechazos son `F5OracleCause::Truth`, de modo que una
// corrupción que cayera por una guarda ajena pasaría la prueba sin proteger a
// la que dice proteger. Es el defecto que este proyecto ya pagó una vez.
// ---------------------------------------------------------------------------

/// El documento de verdad con una de sus líneas reescrita desde su JSON.
///
/// Se reserializa el documento entero, también las líneas intactas, para que
/// la corrupción no se delate por un formato distinto del resto.
fn edit_truth_line(
    original: &str,
    index: usize,
    edit: impl FnOnce(&mut serde_json::Value),
) -> String {
    let mut values = original
        .lines()
        .map(|line| serde_json::from_str::<serde_json::Value>(line).expect("línea JSON"))
        .collect::<Vec<_>>();
    assert!(index < values.len(), "la línea {index} no existe");
    edit(&mut values[index]);
    let mut text = values
        .iter()
        .map(|value| serde_json::to_string(value).expect("serializar"))
        .collect::<Vec<_>>()
        .join("\n");
    text.push('\n');
    text
}

/// El documento de verdad con **todas** sus líneas reescritas desde su JSON.
fn edit_every_truth_line(original: &str, edit: impl Fn(&mut serde_json::Value)) -> String {
    let mut text = original
        .lines()
        .map(|line| {
            let mut value = serde_json::from_str::<serde_json::Value>(line).expect("línea JSON");
            edit(&mut value);
            serde_json::to_string(&value).expect("serializar")
        })
        .collect::<Vec<_>>()
        .join("\n");
    text.push('\n');
    text
}

/// Sustituye una línea entera por un texto arbitrario, conservando el resto.
fn replace_truth_line(original: &str, index: usize, replacement: &str) -> String {
    let mut lines = original.lines().map(str::to_owned).collect::<Vec<_>>();
    assert!(index < lines.len(), "la línea {index} no existe");
    lines[index] = replacement.to_owned();
    let mut text = lines.join("\n");
    text.push('\n');
    text
}

/// El índice de la primera línea de cada clase del documento.
fn first_line_of(original: &str, record_type: &str) -> usize {
    original
        .lines()
        .position(|line| {
            serde_json::from_str::<serde_json::Value>(line).expect("línea JSON")["record_type"]
                == record_type
        })
        .unwrap_or_else(|| panic!("el documento tiene alguna línea {record_type}"))
}

/// Escribe cada corrupción y exige que el recuento la rechace **por su motivo**.
fn recount_rejects_each(label: &str, original: &str, corrupted: &[(&str, &str, String)]) {
    let directory = TempDir::new(label);
    let path = directory.path().join("truth.jsonl");
    fs::write(&path, original).expect("verdad íntegra");
    recount_f5_man70(&path).expect("el documento de partida se reconta");
    for (reason, expected_detail, content) in corrupted {
        assert_ne!(
            content, original,
            "la corrupción «{reason}» tiene que cambiar el documento"
        );
        fs::write(&path, content).expect("verdad corrompida");
        let rejection = recount_f5_man70(&path)
            .err()
            .unwrap_or_else(|| panic!("«{reason}» pasó inadvertida"));
        let context = rejection.diagnostic().context();
        let detail = context.get("detail").expect("todo rechazo lleva detalle");
        assert!(
            detail.contains(expected_detail),
            "«{reason}» se rechazó por otra razón: {detail}"
        );
    }
    // Y la verdad íntegra vuelve a reconteerse: el instrumento no deja el
    // documento roto de una fila a la siguiente.
    fs::write(&path, original).expect("verdad íntegra");
    recount_f5_man70(&path).expect("el documento de partida sigue reconteándose");
}

/// **La cabecera de la verdad, guarda por guarda.**
///
/// El lector independiente de la verdad no se fía de quien la escribió: vuelve
/// a exigir su clase, su versión, su convenio de coordenadas, sus recuentos,
/// sus subpoblaciones ordenadas y sus huellas de fuente. Ninguna de estas
/// exigencias la ejercitaba prueba alguna.
#[test]
fn the_truth_header_rejects_each_corruption_by_its_own_reason() {
    let published = publish("truth-header-corpus", &wide_fixture());
    let original = String::from_utf8(published.bytes("outputs/truth.jsonl")).expect("UTF-8");
    // El documento reserializado desde su JSON tiene que seguir aceptándose:
    // si no, todas las filas caerían por el formato y ninguna diría nada.
    let round_trip = edit_truth_line(&original, 0, |_| {});
    recount_rejects_each(
        "truth-header-corpus-stage",
        &round_trip,
        &[
            (
                "cabecera que no es JSON",
                "cabecera ilegible",
                replace_truth_line(&round_trip, 0, "{ no es JSON"),
            ),
            (
                "cabecera que no es un objeto",
                "no es un objeto",
                replace_truth_line(&round_trip, 0, "[1, 2, 3]"),
            ),
            (
                "cabecera a la que le falta una clave",
                "en lugar de",
                edit_truth_line(&round_trip, 0, |header| {
                    header
                        .as_object_mut()
                        .expect("objeto")
                        .remove("group_digests")
                        .expect("la cabecera declara group_digests");
                }),
            ),
            (
                "record_type que no es una cadena",
                "record_type no es una cadena",
                edit_truth_line(&round_trip, 0, |header| {
                    header["record_type"] = serde_json::Value::from(7_u64);
                }),
            ),
            (
                "record_type de otra clase",
                "record_type no es header",
                edit_truth_line(&round_trip, 0, |header| {
                    header["record_type"] = serde_json::Value::from("haplotype_copy");
                }),
            ),
            (
                "document_kind de otro documento",
                "document_kind no es gps_truth",
                edit_truth_line(&round_trip, 0, |header| {
                    header["document_kind"] = serde_json::Value::from("gps_manifest");
                }),
            ),
            (
                "convenio de coordenadas ajeno",
                "convenio de coordenadas ajeno",
                edit_truth_line(&round_trip, 0, |header| {
                    header["coordinate_convention"] =
                        serde_json::Value::from("one_based_closed_v1");
                }),
            ),
            (
                "populations que no es una lista",
                "populations no es una lista",
                edit_truth_line(&round_trip, 0, |header| {
                    header["populations"] = serde_json::Value::from(2_u64);
                }),
            ),
            (
                "populations vacía",
                "populations vacía",
                edit_truth_line(&round_trip, 0, |header| {
                    header["populations"] = serde_json::Value::Array(Vec::new());
                }),
            ),
            (
                "populations desordenada",
                "populations no está ordenada",
                edit_truth_line(&round_trip, 0, |header| {
                    let listed = header["populations"].as_array().expect("lista").clone();
                    assert!(
                        listed.len() >= 2,
                        "el fixture tiene que traer dos subpoblaciones"
                    );
                    header["populations"] =
                        serde_json::Value::Array(listed.into_iter().rev().collect());
                }),
            ),
            (
                "individual_count que no es un entero",
                "individual_count no es un entero no negativo",
                edit_truth_line(&round_trip, 0, |header| {
                    header["populations"][0]["individual_count"] = serde_json::Value::from("dos");
                }),
            ),
            (
                "source_digests que no es una lista",
                "source_digests no es una lista",
                edit_truth_line(&round_trip, 0, |header| {
                    header["source_digests"] = serde_json::Value::from(1_u64);
                }),
            ),
            (
                "source_digests vacía",
                "source_digests vacía",
                edit_truth_line(&round_trip, 0, |header| {
                    header["source_digests"] = serde_json::Value::Array(Vec::new());
                }),
            ),
            (
                "huella de fuente en mayúsculas",
                "sha256 no es hex minúscula de 64",
                edit_truth_line(&round_trip, 0, |header| {
                    let digest = header["source_digests"][0]["sha256"]
                        .as_str()
                        .expect("huella")
                        .to_uppercase();
                    header["source_digests"][0]["sha256"] = serde_json::Value::from(digest);
                }),
            ),
        ],
    );

    // La matriz retirada **de la cabecera y de cada copia a la vez**: si solo
    // se retirase de la cabecera, el cotejo de fuentes de cada copia mataría
    // antes y esta guarda seguiría sin ejercitarse. Es el fixture saturado que
    // hace falta cuando otra comprobación caza primero.
    let without_matrix = edit_every_truth_line(&round_trip, |record| {
        if record["record_type"] == "header" {
            let kept = record["source_digests"]
                .as_array()
                .expect("lista")
                .iter()
                .filter(|entry| entry["source"]["kind"] != "matrix")
                .cloned()
                .collect::<Vec<_>>();
            assert!(!kept.is_empty(), "queda al menos la fuente de referencia");
            record["source_digests"] = serde_json::Value::Array(kept);
        } else if record["record_type"] == "haplotype_copy" {
            let kept = record["provenance"]["sources"]
                .as_array()
                .expect("lista")
                .iter()
                .filter(|entry| entry["kind"] != "matrix")
                .cloned()
                .collect::<Vec<_>>();
            record["provenance"]["sources"] = serde_json::Value::Array(kept);
        }
    });
    recount_rejects_each(
        "truth-header-matrix",
        &round_trip,
        &[(
            "ninguna fuente es la matriz",
            "ninguna fuente es la matriz",
            without_matrix,
        )],
    );
}

/// **Cada copia haplotípica de la verdad, guarda por guarda.**
///
/// El lector independiente vuelve a exigir de cada copia su pertenencia, su
/// procedencia, su segmento, sus modificaciones, su fragmento vigente y su
/// historial, y exige además que las tres vistas del mismo cambio —la
/// modificación, el fragmento y el hito— digan lo mismo. Ninguna de estas
/// exigencias la ejercitaba prueba alguna: el cruce con los TSV mataba antes
/// cualquier corrupción que llegara por `audit_f5_package`.
#[test]
fn each_truth_copy_rejects_its_corruptions_by_their_own_reason() {
    let published = publish("truth-copy-corpus", &wide_fixture());
    let original = String::from_utf8(published.bytes("outputs/truth.jsonl")).expect("UTF-8");
    let base = edit_truth_line(&original, 0, |_| {});
    let copy = first_line_of(&base, "haplotype_copy");
    let edit = |change: fn(&mut serde_json::Value)| edit_truth_line(&base, copy, change);

    recount_rejects_each(
        "truth-copy-corpus-stage",
        &base,
        &[
            (
                "la pertenencia nombra una subpoblación que la cabecera no declara",
                "ausente de la cabecera",
                edit(|record| record["founder_membership"]["population_id"] = "PZ".into()),
            ),
            (
                "origin ajeno a F5",
                "origin ajeno a F5",
                edit(|record| record["provenance"]["origin"] = "migration".into()),
            ),
            (
                "sources que no es una lista",
                "sources no es una lista",
                edit(|record| record["provenance"]["sources"] = 3.into()),
            ),
            (
                "una copia que declara menos fuentes que la cabecera",
                "no son las",
                edit(|record| {
                    let kept = record["provenance"]["sources"]
                        .as_array()
                        .expect("lista")
                        .iter()
                        .filter(|entry| entry["kind"] != "matrix")
                        .cloned()
                        .collect::<Vec<_>>();
                    record["provenance"]["sources"] = serde_json::Value::Array(kept);
                }),
            ),
            (
                "segments que no es una lista",
                "segments no es una lista",
                edit(|record| record["segments"] = 3.into()),
            ),
            (
                "una copia con dos segmentos",
                "un segmento por secuencia",
                edit(|record| {
                    let first = record["segments"][0].clone();
                    record["segments"] = serde_json::Value::Array(vec![first.clone(), first]);
                }),
            ),
            (
                "el segmento de otra secuencia",
                "el segmento no pertenece a la copia",
                edit(|record| record["segments"][0]["source"]["sequence_id"] = "chrZ".into()),
            ),
            (
                "el segmento que no empieza en el origen",
                "no cubre la secuencia completa",
                edit(|record| record["segments"][0]["source"]["start"] = 1.into()),
            ),
            (
                "modifications que no es una lista",
                "modifications no es una lista",
                edit(|record| record["segments"][0]["modifications"] = 3.into()),
            ),
            (
                // Desde el 05/11/2026 (DTC-107) F5 admite inserción y
                // deleción; una clase fuera de las tres sigue rechazándose.
                "una modificación de clase ajena",
                "solo publica modificaciones SNP, inserción o deleción",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["kind"] = "duplication".into()
                }),
            ),
            (
                "una deleción con las claves de un SNP",
                "en lugar de",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["kind"] = "deletion".into()
                }),
            ),
            (
                "un alelo que no es una base canónica",
                "no es una base canónica",
                edit(|record| record["segments"][0]["modifications"][0]["alternate"] = "N".into()),
            ),
            (
                "un SNP que publica el mismo alelo dos veces",
                "el mismo alelo dos veces",
                edit(|record| {
                    let base = record["segments"][0]["modifications"][0]["reference"].clone();
                    record["segments"][0]["modifications"][0]["alternate"] = base;
                }),
            ),
            (
                "las modificaciones en orden descendente",
                "posición ascendente",
                edit(|record| {
                    let reversed = record["segments"][0]["modifications"]
                        .as_array()
                        .expect("lista")
                        .iter()
                        .rev()
                        .cloned()
                        .collect::<Vec<_>>();
                    assert!(reversed.len() >= 2, "hacen falta dos modificaciones");
                    record["segments"][0]["modifications"] = serde_json::Value::Array(reversed);
                }),
            ),
            (
                "una procedencia que no es de matriz",
                "no procede de una matriz",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["provenance"]["kind"] =
                        "explicit".into();
                }),
            ),
            (
                "una versión de procedencia ajena",
                "versión de procedencia ajena",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["provenance"]["version"] = "2".into();
                }),
            ),
            (
                "una fuente de SNP que no es la matriz declarada",
                "no es la matriz que la cabecera declara",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["provenance"]["source"]["source_id"] =
                        "otra".into();
                }),
            ),
            (
                "una procedencia que nombra otro sitio",
                "no nombra el sitio de su evento",
                edit(|record| {
                    record["segments"][0]["modifications"][0]["provenance"]["matrix"]["variant_id"] =
                        "SITE_AJENO".into();
                }),
            ),
            (
                "current_pieces que no es una lista",
                "current_pieces no es una lista",
                edit(|record| record["current_pieces"] = 3.into()),
            ),
            (
                // Desde el 05/11/2026 (DTC-107) el número de fragmentos se
                // rehace desde las modificaciones: sin indels, uno.
                "una copia con dos fragmentos vigentes",
                "la copia publica 2 fragmentos vigentes y sus modificaciones dan 1",
                edit(|record| {
                    let first = record["current_pieces"][0].clone();
                    record["current_pieces"] = serde_json::Value::Array(vec![first.clone(), first]);
                }),
            ),
            (
                "un fragmento vigente que no viene de la referencia",
                "no procede de la referencia",
                edit(|record| record["current_pieces"][0]["kind"] = "inserted".into()),
            ),
            (
                "un fragmento vigente sobre otra longitud de secuencia",
                "no cubre la misma secuencia",
                edit(|record| {
                    record["current_pieces"][0]["source"]["end"] = 7.into();
                    record["current_pieces"][0]["source"]["sequence_length"] = 7.into();
                }),
            ),
            (
                "snps del fragmento que no es una lista",
                "snps no es una lista",
                edit(|record| record["current_pieces"][0]["snps"] = 3.into()),
            ),
            (
                "un SNP de menos en el fragmento vigente",
                "no traen los mismos SNP",
                edit(|record| {
                    let mut listed = record["current_pieces"][0]["snps"]
                        .as_array()
                        .expect("lista")
                        .clone();
                    assert!(!listed.is_empty(), "el fragmento trae algún SNP");
                    listed.pop();
                    record["current_pieces"][0]["snps"] = serde_json::Value::Array(listed);
                }),
            ),
            (
                "history que no es una lista",
                "history no es una lista",
                edit(|record| record["history"] = 3.into()),
            ),
            (
                "un hito de menos",
                "el historial no coincide con las modificaciones",
                edit(|record| {
                    let mut listed = record["history"].as_array().expect("lista").clone();
                    assert!(!listed.is_empty(), "el historial trae algún hito");
                    listed.pop();
                    record["history"] = serde_json::Value::Array(listed);
                }),
            ),
            (
                "un hito que no es un SNP",
                "solo publica hitos SNP",
                edit(|record| record["history"][0]["kind"] = "deletion".into()),
            ),
            (
                "un hito en otra posición",
                "el historial no coincide con las modificaciones",
                edit(|record| {
                    let position = record["history"][0]["position"].as_u64().expect("posición");
                    record["history"][0]["position"] = (position + 1).into();
                }),
            ),
            (
                "un hito con otra procedencia haplotípica",
                "no repite la procedencia de su modificación",
                edit(|record| {
                    record["history"][0]["provenance"]["matrix"]["matrix_source_id"] =
                        "HAP_AJENO".into();
                }),
            ),
        ],
    );
}

/// Otra base canónica distinta de la dada.
fn another_base(base: &str) -> &'static str {
    match base {
        "A" => "C",
        _ => "A",
    }
}

/// **Cada genotipo de la verdad, guarda por guarda.**
///
/// El recuento independiente no se cree ninguna de las cifras que el genotipo
/// publica: recalcula la dosis **desde sus portadores**, comprueba que el
/// locus mide una base, que los alelos son los del sitio y que los portadores
/// son exactamente las copias de la ploidía. Ninguna de estas exigencias la
/// ejercitaba prueba alguna.
#[test]
fn each_truth_genotype_rejects_its_corruptions_by_their_own_reason() {
    let published = publish("truth-genotype-corpus", &wide_fixture());
    let original = String::from_utf8(published.bytes("outputs/truth.jsonl")).expect("UTF-8");
    let base = edit_truth_line(&original, 0, |_| {});
    let genotype = first_line_of(&base, "genotype");
    let edit = |change: fn(&mut serde_json::Value)| edit_truth_line(&base, genotype, change);

    recount_rejects_each(
        "truth-genotype-corpus-stage",
        &base,
        &[
            (
                // Desde el 05/11/2026 (DTC-107) un caso `indel` es admisible,
                // pero no sobre un sitio cuyo `ref`/`alt` describe un SNP; y una
                // clase fuera de las dos se rechaza por sí misma.
                "un caso SNP declarado indel",
                "case_kind no es la clase que ref/alt describen",
                edit(|record| record["case_kind"] = "indel".into()),
            ),
            (
                "un caso de clase ajena",
                "solo publica casos SNP o indel",
                edit(|record| record["case_kind"] = "repeat".into()),
            ),
            (
                "un genotipo de otra referencia",
                "otra referencia que la cabecera",
                edit(|record| record["reference_id"] = "otra".into()),
            ),
            (
                // Desde el 05/11/2026 (DTC-107) el locus se deduce de ref/alt.
                "un locus que mide dos bases",
                "el locus no es el que ref/alt fijan en la referencia",
                edit(|record| {
                    let end = record["locus"]["end"].as_u64().expect("fin");
                    record["locus"]["end"] = (end + 1).into();
                }),
            ),
            (
                "f5_locus que repite el alelo",
                "repite el alelo",
                edit(|record| {
                    let reference = record["f5_locus"]["ref"].clone();
                    record["f5_locus"]["alt"] = reference;
                }),
            ),
            (
                "f5_locus de una subpoblación no declarada",
                "no declarada",
                edit(|record| record["f5_locus"]["population_id"] = "PZ".into()),
            ),
            (
                "alleles que no es una lista",
                "alleles no es una lista",
                edit(|record| record["alleles"] = 3.into()),
            ),
            (
                "un alelo sin kind",
                "alelo sin kind",
                edit(|record| record["alleles"][0] = serde_json::json!({})),
            ),
            (
                "un alelo tipado que no es el ALT del locus",
                "no es el ALT del locus",
                edit(|record| {
                    let alt = record["f5_locus"]["alt"].as_str().expect("alt").to_owned();
                    record["alleles"][1]["base"] = another_base(&alt).into();
                }),
            ),
            (
                "dos alelos alternativos en un sitio bialélico",
                "dos alelos alternativos",
                edit(|record| {
                    let alternate = record["alleles"][1].clone();
                    let mut listed = record["alleles"].as_array().expect("lista").clone();
                    listed.push(alternate);
                    record["alleles"] = serde_json::Value::Array(listed);
                }),
            ),
            (
                // Desde el 05/11/2026 (DTC-107) `deletion` e `insertion` son
                // clases F5; `repeat` sigue siendo ajena.
                "un alelo de una clase ajena a F5",
                "ajeno a F5",
                edit(|record| record["alleles"][0]["kind"] = "repeat".into()),
            ),
            (
                "un sitio que no publica su alelo alternativo",
                "no publica su alelo alternativo",
                edit(|record| record["alleles"][1] = serde_json::json!({"kind": "reference"})),
            ),
            (
                "allele_dosages que no es una lista",
                "allele_dosages no es una lista",
                edit(|record| record["allele_dosages"] = 3.into()),
            ),
            (
                "una dosis que no es entera",
                "dosis no entera",
                edit(|record| record["allele_dosages"][0] = "cero".into()),
            ),
            (
                "una dosis de menos",
                "no acompañan a los alelos",
                edit(|record| {
                    let mut listed = record["allele_dosages"].as_array().expect("lista").clone();
                    listed.pop();
                    record["allele_dosages"] = serde_json::Value::Array(listed);
                }),
            ),
            (
                "carriers que no es una lista",
                "carriers no es una lista",
                edit(|record| record["carriers"] = 3.into()),
            ),
            (
                "un portador con un índice de alelo inexistente",
                "fuera de la lista de alelos",
                edit(|record| record["carriers"][0]["allele_index"] = 9.into()),
            ),
            (
                "un portador de otro individuo",
                "no es una copia de su individuo",
                edit(|record| record["carriers"][0]["copy"]["individual_id"] = "ajeno".into()),
            ),
            (
                "un portador que ninguna copia publicada sostiene",
                "no tiene copia publicada",
                edit(|record| record["carriers"][0]["copy"]["copy_index"] = 9.into()),
            ),
            (
                "un portador de menos para la ploidía declarada",
                "no son las copias de la ploidía",
                edit(|record| {
                    let mut listed = record["carriers"].as_array().expect("lista").clone();
                    assert!(listed.len() >= 2, "la ploidía del fixture es dos");
                    listed.pop();
                    record["carriers"] = serde_json::Value::Array(listed);
                }),
            ),
        ],
    );
}

/// Las líneas del documento, ya parseadas.
fn truth_values(original: &str) -> Vec<serde_json::Value> {
    original
        .lines()
        .map(|line| serde_json::from_str::<serde_json::Value>(line).expect("línea JSON"))
        .collect()
}

/// Reconstruye el documento a partir de sus líneas ya parseadas.
fn truth_document(values: &[serde_json::Value]) -> String {
    let mut text = values
        .iter()
        .map(|value| serde_json::to_string(value).expect("serializar"))
        .collect::<Vec<_>>()
        .join("\n");
    text.push('\n');
    text
}

/// El documento con dos de sus líneas intercambiadas.
fn swap_truth_lines(original: &str, left: usize, right: usize) -> String {
    let mut values = truth_values(original);
    assert_ne!(left, right, "intercambiar una línea consigo misma no muta");
    values.swap(left, right);
    truth_document(&values)
}

/// El documento con una línea trasladada a otra posición.
fn move_truth_line(original: &str, from: usize, to: usize) -> String {
    let mut values = truth_values(original);
    let line = values.remove(from);
    values.insert(to, line);
    truth_document(&values)
}

/// Índices de las líneas de una clase.
fn lines_of(original: &str, record_type: &str) -> Vec<usize> {
    truth_values(original)
        .iter()
        .enumerate()
        .filter(|(_, value)| value["record_type"] == record_type)
        .map(|(index, _)| index)
        .collect()
}

/// **El documento de verdad como bytes: presencia, codificación y fin de línea.**
///
/// Son las guardas que no miran ningún campo, sino el fichero: que exista, que
/// no esté vacío, que sea texto y que cada línea que el lector consume termine
/// en LF. Ninguna se ejercitaba.
#[test]
fn the_recount_rejects_the_document_as_bytes() {
    let published = publish("truth-bytes", &wide_fixture());
    let original = String::from_utf8(published.bytes("outputs/truth.jsonl")).expect("UTF-8");
    let directory = TempDir::new("truth-bytes-stage");
    let path = directory.path().join("truth.jsonl");

    // Un documento que no está.
    let missing = directory.path().join("no-existe.jsonl");
    let rejection = recount_f5_man70(&missing).expect_err("un documento ausente");
    assert_eq!(rejection.cause(), F5OracleCause::ArtifactMissing);

    fs::write(&path, &original).expect("verdad íntegra");
    recount_f5_man70(&path).expect("el documento de partida se reconta");

    for (reason, expected_detail, bytes) in [
        ("documento vacío", "documento vacío", Vec::new()),
        (
            "cabecera sin LF",
            "falta el LF final",
            original
                .lines()
                .next()
                .expect("cabecera")
                .as_bytes()
                .to_vec(),
        ),
        (
            "documento sin LF final",
            "falta el LF final",
            original.trim_end_matches('\n').as_bytes().to_vec(),
        ),
        ("cabecera que no es texto", "UTF-8", {
            let mut bytes = original.as_bytes().to_vec();
            bytes.insert(1, 0xFF);
            bytes
        }),
        ("una copia que no es texto", "UTF-8", {
            let mut bytes = original.as_bytes().to_vec();
            let after_header = bytes
                .iter()
                .position(|byte| *byte == b'\n')
                .expect("la cabecera termina en LF")
                + 1;
            bytes.insert(after_header + 1, 0xFF);
            bytes
        }),
    ] {
        assert_ne!(
            bytes,
            original.as_bytes(),
            "la corrupción «{reason}» tiene que cambiar el documento"
        );
        fs::write(&path, &bytes).expect("verdad corrompida");
        let rejection = recount_f5_man70(&path)
            .err()
            .unwrap_or_else(|| panic!("«{reason}» pasó inadvertida"));
        let context = rejection.diagnostic().context();
        let detail = context.get("detail").expect("todo rechazo lleva detalle");
        assert!(
            detail.contains(expected_detail),
            "«{reason}» se rechazó por otra razón: {detail}"
        );
    }
}

/// **El documento de verdad como conjunto: orden, unicidad y cifras globales.**
///
/// Estas guardas no juzgan un registro, sino la relación entre todos: que las
/// copias precedan a los genotipos, que unas y otros lleguen en su orden
/// canónico, que ningún identificador se repita y que las cifras de la
/// cabecera sean las que el documento trae. Ninguna se ejercitaba.
#[test]
fn the_recount_rejects_each_document_level_corruption() {
    let published = publish("truth-document", &wide_fixture());
    let original = String::from_utf8(published.bytes("outputs/truth.jsonl")).expect("UTF-8");
    let base = edit_truth_line(&original, 0, |_| {});
    let copies = lines_of(&base, "haplotype_copy");
    let genotypes = lines_of(&base, "genotype");
    assert!(copies.len() >= 4 && genotypes.len() >= 4, "fixture ancho");
    let last_copy = *copies.last().expect("alguna copia");
    let first_genotype = genotypes[0];
    let last_genotype = *genotypes.last().expect("algún genotipo");

    // Dos genotipos consecutivos del mismo grupo, para el orden interno.
    let values = truth_values(&base);
    let same_group = genotypes
        .windows(2)
        .find(|pair| {
            values[pair[0]]["f5_locus"]["population_id"]
                == values[pair[1]]["f5_locus"]["population_id"]
                && values[pair[0]]["f5_locus"]["block_id"]
                    == values[pair[1]]["f5_locus"]["block_id"]
        })
        .map(|pair| (pair[0], pair[1]))
        .expect("dos genotipos consecutivos del mismo bloque");
    // Dos genotipos consecutivos del mismo sitio, para la estabilidad del locus.
    let same_site = genotypes
        .windows(2)
        .find(|pair| {
            values[pair[0]]["f5_locus"]["site_id"] == values[pair[1]]["f5_locus"]["site_id"]
        })
        .map(|pair| (pair[0], pair[1]))
        .expect("dos genotipos consecutivos del mismo sitio");
    // Dos genotipos consecutivos de la misma subpoblación y distinto sitio,
    // para la colisión de posiciones.
    let other_site = genotypes
        .windows(2)
        .find(|pair| {
            values[pair[0]]["f5_locus"]["population_id"]
                == values[pair[1]]["f5_locus"]["population_id"]
                && values[pair[0]]["f5_locus"]["site_id"] != values[pair[1]]["f5_locus"]["site_id"]
        })
        .map(|pair| (pair[0], pair[1]))
        .expect("dos genotipos consecutivos de distinto sitio");

    let mut with_extra_copy = truth_values(&base);
    with_extra_copy.push(with_extra_copy[copies[0]].clone());
    let copy_after_genotype = truth_document(&with_extra_copy);

    let mut with_empty_line = base.lines().map(str::to_owned).collect::<Vec<_>>();
    with_empty_line.insert(2, String::new());
    let empty_line = with_empty_line.join("\n") + "\n";

    let first_copy_id = truth_values(&base)[copies[0]]["founder_membership"]["founder_copy_id"]
        .as_str()
        .expect("FCP_")
        .to_owned();

    recount_rejects_each(
        "truth-document-stage",
        &base,
        &[
            (
                "dos subpoblaciones con ploidías distintas",
                "no declaran la misma ploidía",
                edit_truth_line(&base, 0, |header| {
                    header["populations"][1]["ploidy"] = 3.into();
                }),
            ),
            (
                "una ploidía que no cabe en un byte",
                "no cabe en u8",
                edit_truth_line(&base, 0, |header| {
                    for entry in header["populations"].as_array_mut().expect("lista") {
                        entry["ploidy"] = 300.into();
                    }
                }),
            ),
            (
                "una ploidía de cero",
                "la ploidía declarada es cero",
                edit_truth_line(&base, 0, |header| {
                    for entry in header["populations"].as_array_mut().expect("lista") {
                        entry["ploidy"] = 0.into();
                    }
                }),
            ),
            (
                "un locus cuyo recuento no cubre a sus individuos",
                "individuos y la cabecera declara",
                edit_truth_line(&base, 0, |header| {
                    let count = header["populations"][0]["individual_count"]
                        .as_u64()
                        .expect("individuos");
                    header["populations"][0]["individual_count"] = (count + 1).into();
                }),
            ),
            ("una línea vacía", "línea vacía prohibida", empty_line),
            (
                "un registro que no es JSON",
                "registro ilegible",
                replace_truth_line(&base, copies[0], "{ no es JSON"),
            ),
            (
                "un registro sin record_type",
                "registro sin record_type",
                replace_truth_line(&base, copies[0], "{}"),
            ),
            (
                "un registro de clase desconocida",
                "record_type desconocido",
                edit_truth_line(&base, copies[0], |record| {
                    record["record_type"] = "otra_cosa".into();
                }),
            ),
            (
                "una copia después de los genotipos",
                "una copia aparece después de un genotipo",
                copy_after_genotype,
            ),
            (
                "dos copias intercambiadas",
                "las copias no llegan por referencia",
                swap_truth_lines(&base, copies[0], copies[1]),
            ),
            (
                "una copia con un índice fuera de la ploidía",
                "copy_index fuera de 0..ploidy-1",
                edit_truth_line(&base, last_copy, |record| {
                    record["identity"]["copy_index"] = 5.into();
                    record["phase"] = 5.into();
                }),
            ),
            (
                "dos copias con el mismo FCP_",
                "un founder_copy_id se repite",
                edit_truth_line(&base, last_copy, {
                    // El literal se toma del documento, no se inventa.
                    let identifier = first_copy_id.clone();
                    move |record| {
                        record["founder_membership"]["founder_copy_id"] = identifier.into();
                    }
                }),
            ),
            (
                "un grupo que vuelve a aparecer",
                "vuelve a aparecer",
                move_truth_line(&base, first_genotype, last_genotype),
            ),
            (
                "los grupos en orden descendente",
                "subpoblación y bloque ascendentes",
                move_truth_line(&base, last_genotype, first_genotype),
            ),
            (
                "dos genotipos de un bloque intercambiados",
                "por site_id e individuo",
                swap_truth_lines(&base, same_group.0, same_group.1),
            ),
            (
                // La base de referencia es el **único** campo del locus que puede
                // cambiar sin que otra guarda lo cace antes: el `case_id` que
                // DTC-061 deriva no la incluye, y la comparación de alelos solo
                // mira el alternativo. Mover la posición, el bloque o el alelo
                // moriría por el `case_id`, por el orden de grupos o por el alelo,
                // y esta guarda seguiría sin ejercitarse.
                "un sitio que cambia de base de referencia a mitad de su grupo",
                "cambia de bloque, secuencia, posición o alelos",
                edit_truth_line(&base, same_site.1, |record| {
                    let alternate = record["f5_locus"]["alt"].as_str().expect("alt").to_owned();
                    let reference = record["f5_locus"]["ref"].as_str().expect("ref").to_owned();
                    let replacement = ["A", "C", "G", "T"]
                        .into_iter()
                        .find(|base| *base != alternate && *base != reference)
                        .expect("queda otra base");
                    record["f5_locus"]["ref"] = replacement.into();
                }),
            ),
        ],
    );
    // `other_site` se conserva por documentación de lo que **no** se alcanza:
    // la colisión de dos loci de la misma subpoblación en la misma posición
    // exigiría rederivar el `case_id` dentro de la prueba.
    let _ = other_site;
}

// ---------------------------------------------------------------------------
// Guardas que ninguna prueba disparaba (DT-001): cada una, por su motivo exacto
// ---------------------------------------------------------------------------
//
// La puerta de cobertura mide si una guarda **se dispara**, no si una prueba
// **fallaría** si la guarda estuviera mal escrita. Por eso cada caso de aquí
// exige tres cosas a la vez: la **causa** tipada, un **fragmento del detalle**
// que solo esa guarda escribe, y que la corrupción **cambie** de verdad el
// paquete. Con solo la causa, muchas guardas de una misma tabla son
// intercambiables: quitar una deja que otra cace el caso con la misma causa.

impl Staged {
    /// Como [`Staged::rewrite`], pero con bytes que pueden no ser UTF-8.
    fn rewrite_bytes(&mut self, relative: &str, contents: &[u8]) {
        fs::write(self.root.join(relative), contents).expect("artefacto reescrito");
        let size = contents.len() as u64;
        let digest = sha256(contents);
        if relative == TRUTH_PATH {
            self.declaration.truth.size_bytes = size;
            self.declaration.truth.sha256 = digest;
            return;
        }
        let link = self
            .declaration
            .artifacts
            .iter_mut()
            .find(|link| link.path == relative)
            .expect("enlace del artefacto");
        link.size_bytes = size;
        link.sha256 = digest;
    }

    /// Reescribe un artefacto de texto con una función de su contenido.
    fn edit(&mut self, relative: &str, change: impl FnOnce(&str) -> String) {
        let original = self.text(relative);
        let corrupted = change(&original);
        self.rewrite(relative, &corrupted);
    }

    /// Huella del paquete entero y de su declaración: si una corrupción no la
    /// mueve, no ha corrompido nada.
    fn fingerprint(&self) -> String {
        let mut hasher = Sha256::new();
        hasher.update(format!("{:?}", self.declaration).as_bytes());
        for path in [
            LAYOUT_PATH,
            SITES_PATH,
            HAPLOTYPES_PATH,
            FREQUENCIES_PATH,
            LD_PATH,
            FOUNDERS_PATH,
            ATTEMPTS_PATH,
            TRUTH_PATH,
        ] {
            hasher.update(fs::read(self.root.join(path)).unwrap_or_default());
        }
        format!("{:x}", hasher.finalize())
    }
}

fn detail_of(rejection: &F5OracleRejection) -> String {
    rejection
        .diagnostic()
        .context()
        .get("detail")
        .expect("todo rechazo lleva detalle")
        .clone()
}

/// Una corrupción, la causa con la que debe morir y el fragmento de detalle
/// que identifica a **su** guarda.
struct GuardCase {
    name: &'static str,
    cause: F5OracleCause,
    detail: &'static str,
    corrupt: Box<dyn Fn(&mut Staged)>,
}

fn guard_case(
    name: &'static str,
    cause: F5OracleCause,
    detail: &'static str,
    corrupt: impl Fn(&mut Staged) + 'static,
) -> GuardCase {
    GuardCase {
        name,
        cause,
        detail,
        corrupt: Box::new(corrupt),
    }
}

/// Aplica cada corrupción a una copia limpia del paquete y exige que el
/// oráculo la rechace con su causa y su detalle.
fn assert_each_guard_fires(published: &Published, cases: Vec<GuardCase>) {
    assert!(!cases.is_empty(), "un corpus vacío no prueba nada");
    for case in cases {
        let mut staged = Staged::new(published, "guard-case");
        staged.audit().expect("el paquete íntegro es válido");
        let before = staged.fingerprint();
        (case.corrupt)(&mut staged);
        assert_ne!(
            staged.fingerprint(),
            before,
            "«{}»: la corrupción no cambió el paquete",
            case.name
        );
        let rejection = audit_f5_package(&staged.root, &staged.declaration)
            .err()
            .unwrap_or_else(|| panic!("«{}» pasó inadvertida", case.name));
        let detail = detail_of(&rejection);
        assert_eq!(
            rejection.cause(),
            case.cause,
            "«{}» murió por {:?} ({detail}) y le corresponde {:?}",
            case.name,
            rejection.cause(),
            case.cause
        );
        assert!(
            detail.contains(case.detail),
            "«{}» se rechazó por otra razón: {detail}",
            case.name
        );
    }
}

/// El texto con la fila `row` (0 = primera fila de datos) reescrita.
fn map_row(text: &str, row: usize, change: impl FnOnce(&mut Vec<String>)) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let mut columns: Vec<String> = lines[row + 1].split('\t').map(str::to_owned).collect();
    change(&mut columns);
    lines[row + 1] = columns.join("\t");
    format!("{}\n", lines.join("\n"))
}

/// El texto sin la fila `row`.
fn remove_row(text: &str, row: usize) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    lines.remove(row + 1);
    format!("{}\n", lines.join("\n"))
}

/// El texto con una fila copiada de otra e insertada tras ella.
fn duplicate_row_after(text: &str, row: usize) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let copy = lines[row + 1].clone();
    lines.insert(row + 2, copy);
    format!("{}\n", lines.join("\n"))
}

/// **Los bytes de un TSV: codificación, fin de línea, columnas y números.**
///
/// Son las guardas del lector de filas que no miran el contenido de ninguna
/// celda sino su forma. Ninguna se disparaba nunca con una fila corrupta.
#[test]
fn the_tsv_reader_refuses_each_malformed_row_by_its_own_reason() {
    let published = publish("tsv-shape", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "cabecera que no es texto",
                F5OracleCause::ByteContract,
                "UTF-8",
                |staged| {
                    let mut bytes = staged.text(LAYOUT_PATH).into_bytes();
                    bytes.insert(1, 0xFF);
                    staged.rewrite_bytes(LAYOUT_PATH, &bytes);
                },
            ),
            guard_case(
                "un artefacto vacío",
                F5OracleCause::ByteContract,
                "está vacío",
                |staged| staged.rewrite(SITES_PATH, ""),
            ),
            guard_case(
                "una fila que no es texto",
                F5OracleCause::ByteContract,
                "UTF-8",
                |staged| {
                    let mut bytes = staged.text(SITES_PATH).into_bytes();
                    let after_header =
                        bytes.iter().position(|byte| *byte == b'\n').expect("LF") + 1;
                    bytes.insert(after_header + 1, 0xFF);
                    staged.rewrite_bytes(SITES_PATH, &bytes);
                },
            ),
            guard_case(
                "un CR al final de una fila de datos",
                F5OracleCause::ByteContract,
                "CR prohibido",
                |staged| {
                    staged.edit(SITES_PATH, |text| {
                        let first = text.find('\n').expect("cabecera") + 1;
                        let second = first + text[first..].find('\n').expect("fila");
                        format!("{}\r{}", &text[..second], &text[second..])
                    });
                },
            ),
            guard_case(
                "una fila con una columna de más",
                F5OracleCause::ByteContract,
                "columnas",
                |staged| {
                    staged.edit(SITES_PATH, |text| {
                        map_row(text, 0, |columns| columns.push("extra".to_owned()))
                    });
                },
            ),
            guard_case(
                "un entero con cero a la izquierda",
                F5OracleCause::BlockLayout,
                "no es un entero decimal canónico",
                |staged| {
                    staged.edit(LAYOUT_PATH, |text| set_cell(text, 0, 2, "01"));
                },
            ),
            guard_case(
                "un entero que no cabe en u64",
                F5OracleCause::BlockLayout,
                "no cabe en u64",
                |staged| {
                    staged.edit(LAYOUT_PATH, |text| {
                        set_cell(text, 0, 2, "99999999999999999999")
                    });
                },
            ),
            guard_case(
                "una probabilidad por encima de uno",
                F5OracleCause::Marginal,
                "[0,1]",
                |staged| {
                    staged.edit(FREQUENCIES_PATH, |text| set_cell(text, 0, 4, "1.5"));
                },
            ),
            guard_case(
                "una base que no es canónica",
                F5OracleCause::Site,
                "no es una base canónica",
                |staged| {
                    staged.edit(SITES_PATH, |text| set_cell(text, 0, 5, "N"));
                },
            ),
        ],
    );
}

/// **El layout y los sitios: geometría, orden y cotas.**
///
/// Cada caso rompe una sola propiedad del reparto físico y exige el detalle de
/// la guarda que la vigila: varias comparten causa, de modo que sin el detalle
/// una podría desaparecer sin que ninguna prueba muriera.
#[test]
fn the_layout_and_the_sites_refuse_each_broken_property_by_its_own_reason() {
    let published = publish("layout-sites", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "dos longitudes que suman más que u64",
                F5OracleCause::ResourceBound,
                "desborda u64",
                |staged| {
                    staged.edit(LAYOUT_PATH, |text| {
                        let huge = "9223372036854775808";
                        let text = map_row(text, 0, |columns| {
                            columns[3] = huge.to_owned();
                            columns[4] = huge.to_owned();
                        });
                        set_cell(&text, 1, 4, huge)
                    });
                },
            ),
            guard_case(
                "dos bloques con las coordenadas intercambiadas: rompen el orden",
                F5OracleCause::BlockLayout,
                "rompe el orden FASTA",
                |staged| {
                    // Se intercambian las coordenadas y no las filas enteras:
                    // con la fila entera movida, el identificador que ya no
                    // corresponde a su ordinal moriría antes por identidad.
                    staged.edit(LAYOUT_PATH, |text| {
                        let text = map_row(text, 0, |columns| {
                            columns[2] = "4".to_owned();
                            columns[3] = "6".to_owned();
                        });
                        map_row(&text, 1, |columns| {
                            columns[2] = "1".to_owned();
                            columns[3] = "3".to_owned();
                        })
                    });
                },
            ),
            guard_case(
                "una secuencia que reaparece tras otra, sin solaparse con nada",
                F5OracleCause::BlockLayout,
                "rompe el orden FASTA",
                |staged| {
                    // El último bloque vuelve a `chr1`, más allá de todo lo
                    // colocado: no solapa con ninguno, y solo el orden de secuencias
                    // lo delata.
                    staged.edit(LAYOUT_PATH, |text| {
                        map_row(text, 3, |columns| {
                            columns[1] = "chr1".to_owned();
                            columns[2] = "7".to_owned();
                            columns[3] = "9".to_owned();
                        })
                    });
                },
            ),
            guard_case(
                "dos bloques de una secuencia que se solapan",
                F5OracleCause::BlockLayout,
                "rompe el orden FASTA",
                |staged| {
                    staged.edit(LAYOUT_PATH, |text| {
                        // El segundo bloque de chr1 empieza en la última base del
                        // primero: el orden por inicio sigue creciendo y solo la
                        // ausencia de solape lo delata.
                        let text = set_cell(text, 1, 2, "3");
                        set_cell(&text, 1, 4, "4")
                    });
                },
            ),
            guard_case(
                "un layout sin ningún bloque",
                F5OracleCause::BlockLayout,
                "no coloca ningún bloque",
                |staged| {
                    staged.edit(LAYOUT_PATH, |text| {
                        format!("{}\n", text.lines().next().expect("cabecera"))
                    });
                },
            ),
            guard_case(
                "un layout que coloca más bases que las elegibles selladas",
                F5OracleCause::ResourceBound,
                "elegibles",
                |staged| staged.declaration.bounds.eligible_bases = 1,
            ),
            guard_case(
                "un sitio en un bloque que el layout no tiene",
                F5OracleCause::Site,
                "no existe en el layout",
                |staged| {
                    staged.edit(SITES_PATH, |text| set_cell(text, 0, 0, "BLK_INEXISTENTE"));
                },
            ),
            guard_case(
                "los bloques de los sitios en orden descendente",
                F5OracleCause::Site,
                "no llegan por block_id ascendente",
                |staged| staged.edit(SITES_PATH, |text| swap_rows(text, 0, 3)),
            ),
            guard_case(
                "un sitio que nombra la secuencia de otro bloque",
                F5OracleCause::Site,
                "no nombra la secuencia de su bloque",
                |staged| {
                    staged.edit(SITES_PATH, |text| set_cell(text, 0, 3, "chr2"));
                },
            ),
            guard_case(
                "un sitio fuera de su bloque",
                F5OracleCause::Site,
                "cae fuera de su bloque",
                |staged| {
                    staged.edit(SITES_PATH, |text| set_cell(text, 0, 4, "9"));
                },
            ),
            guard_case(
                "un bloque sin ningún sitio",
                F5OracleCause::Site,
                "no publica ningún sitio",
                |staged| {
                    staged.edit(SITES_PATH, |text| {
                        // El último bloque por identificador son las tres últimas filas.
                        let rows = text.lines().count() - 1;
                        let mut text = text.to_owned();
                        for row in (rows - 3..rows).rev() {
                            text = remove_row(&text, row);
                        }
                        text
                    });
                },
            ),
        ],
    );
}

/// **Las unidades bloque×subpoblación y los intentos.**
///
/// El recorrido por unidades lo comparten cuatro ficheros; se ejercita con el de
/// haplotipos y con el de intentos, y cada caso exige el detalle propio.
#[test]
fn the_unit_walk_and_the_attempts_refuse_each_broken_property_by_its_own_reason() {
    let published = publish("units-attempts", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "unidades de haplotipos fuera de orden",
                F5OracleCause::Haplotype,
                "no llegan por subpoblación y block_id ascendentes",
                |staged| {
                    // La primera fila pasa a ser la de la tercera unidad: la
                    // segunda vuelve a una unidad anterior.
                    staged.edit(HAPLOTYPES_PATH, |text| swap_rows(text, 0, 2));
                },
            ),
            guard_case(
                "una unidad de haplotipos que nunca se publica",
                F5OracleCause::Haplotype,
                "falta alguna unidad",
                |staged| {
                    staged.edit(HAPLOTYPES_PATH, |text| {
                        let rows = text.lines().count() - 1;
                        remove_row(&remove_row(text, rows - 1), rows - 2)
                    });
                },
            ),
            guard_case(
                "una fila de intentos de una subpoblación que no existe",
                F5OracleCause::Attempt,
                "no es una subpoblación declarada",
                |staged| staged.edit(ATTEMPTS_PATH, |text| set_cell(text, 0, 0, "PZ")),
            ),
            guard_case(
                "una fila de intentos de un bloque que no existe",
                F5OracleCause::Attempt,
                "no existe en el layout",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| {
                        set_cell(text, 0, 1, "BLK_INEXISTENTE")
                    });
                },
            ),
            guard_case(
                "dos intentos de una unidad con el mismo índice",
                F5OracleCause::Attempt,
                "no llegan por índice ascendente",
                |staged| {
                    // Las filas 1..=3 son los intentos 0, 1 y 2 de una unidad.
                    staged.edit(ATTEMPTS_PATH, |text| set_cell(text, 2, 2, "0"));
                },
            ),
            guard_case(
                "la última unidad sin ningún intento marcado como mejor",
                F5OracleCause::Attempt,
                "marca 0 intentos como mejor",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| {
                        let last = text.lines().count() - 2;
                        set_cell(text, last, 11, "false")
                    });
                },
            ),
            guard_case(
                "el mejor intento publica un máximo marginal que los marginales no dan",
                F5OracleCause::Attempt,
                "los marginales dan",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| {
                        // Se toma la fila marcada como mejor de la primera unidad y
                        // se le pone un máximo que no es el observado.
                        let row = text
                            .lines()
                            .skip(1)
                            .position(|line| line.ends_with("\ttrue"))
                            .expect("un mejor intento");
                        let observed = cell(text, row, 10);
                        let moved = if observed == "0.5" { "0.25" } else { "0.5" };
                        set_cell(text, row, 10, moved)
                    });
                },
            ),
        ],
    );
}

/// **Los haplotipos y las marginales: rangos, `q`, filas de más y de menos.**
#[test]
fn the_haplotype_and_marginal_tables_refuse_each_broken_property_by_its_own_reason() {
    let published = publish("haplotypes-marginals", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "una unidad con una fila haplotípica de más",
                F5OracleCause::Haplotype,
                "más filas que el recuento rederivado admite",
                |staged| {
                    staged.edit(HAPLOTYPES_PATH, |text| {
                        let text = duplicate_row_after(text, 1);
                        set_cell(&text, 2, 3, "2")
                    });
                },
            ),
            guard_case(
                "una q igual a cero",
                F5OracleCause::Haplotype,
                "no pertenece a (0,1]",
                |staged| {
                    staged.edit(HAPLOTYPES_PATH, |text| set_cell(text, 0, 4, "0"));
                },
            ),
            guard_case(
                "una q por encima de uno",
                F5OracleCause::Haplotype,
                "no pertenece a (0,1]",
                |staged| {
                    staged.edit(HAPLOTYPES_PATH, |text| set_cell(text, 0, 4, "2"));
                },
            ),
            guard_case(
                "una unidad con menos filas haplotípicas que su recuento",
                F5OracleCause::Haplotype,
                "publica 1 filas y el recuento rederivado es 2",
                |staged| staged.edit(HAPLOTYPES_PATH, |text| remove_row(text, 1)),
            ),
            guard_case(
                "una unidad marginal con un sitio de más",
                F5OracleCause::Marginal,
                "más sitios que su bloque",
                |staged| {
                    // La última fila de la primera unidad, repetida.
                    staged.edit(FREQUENCIES_PATH, |text| duplicate_row_after(text, 2));
                },
            ),
            guard_case(
                "un sitio marginal repetido",
                F5OracleCause::Marginal,
                "estrictamente creciente",
                |staged| {
                    staged.edit(FREQUENCIES_PATH, |text| {
                        let first = cell(text, 0, 2);
                        set_cell(text, 1, 2, &first)
                    });
                },
            ),
            guard_case(
                "un error absoluto que no es |realizado - objetivo|",
                F5OracleCause::Marginal,
                "abs_error no es",
                |staged| {
                    staged.edit(FREQUENCIES_PATH, |text| set_cell(text, 0, 6, "0"));
                },
            ),
        ],
    );
}

/// El texto con cada grupo consecutivo de `group` filas de datos permutado
/// intercambiando sus dos primeras filas.
fn swap_first_two_rows_of_every_group(text: &str, group: usize) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let rows = lines.len() - 1;
    assert_eq!(rows % group, 0, "las filas no forman grupos completos");
    for start in (0..rows).step_by(group) {
        lines.swap(start + 1, start + 2);
    }
    format!("{}\n", lines.join("\n"))
}

/// **La evaluación del desequilibrio de ligamiento, guarda por guarda.**
///
/// Con el perfil disperso, dos bins de cada unidad son `not_applicable` y dos
/// `evaluated`: las dos ramas del estado se ejercitan sobre un paquete real.
#[test]
fn the_ld_evaluation_refuses_each_broken_property_by_its_own_reason() {
    let published = publish("ld-evaluation", &sparse_fixture());
    let ld = F5OracleCause::LinkageDisequilibrium;
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "una subpoblación sin bins LD en el perfil declarado",
                ld,
                "no declara bins LD para P1",
                |staged| staged.declaration.ld_bins.clear(),
            ),
            guard_case(
                "una unidad que publica un bin de más",
                ld,
                "más bins que su perfil",
                |staged| staged.edit(LD_PATH, |text| duplicate_row_after(text, 3)),
            ),
            guard_case(
                "bins que no llegan por inicio ascendente",
                ld,
                "no llegan por inicio ascendente",
                |staged| {
                    // Los dos documentos —la tabla y el perfil declarado— cambian
                    // a la vez el orden de sus dos primeros bins: con solo uno
                    // moriría por no ser el bin que el perfil declara.
                    staged.edit(LD_PATH, |text| swap_first_two_rows_of_every_group(text, 4));
                    staged.declaration.ld_bins.swap(0, 1);
                },
            ),
            guard_case(
                "un objetivo que no es el del perfil",
                ld,
                "no son los del perfil",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 7, "0.5"));
                },
            ),
            guard_case(
                "una tolerancia que no es la del perfil",
                ld,
                "no son los del perfil",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 8, "0.25"));
                },
            ),
            guard_case(
                "un bin evaluado sin ninguna pareja",
                ld,
                "no puede tener cero parejas",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 4, "evaluated"));
                },
            ),
            guard_case(
                "un bin evaluado con la media en NA",
                ld,
                "NA fuera de un bin no aplicable",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 1, 6, "NA"));
                },
            ),
            guard_case(
                "un bin evaluado con el error en NA",
                ld,
                "NA fuera de un bin no aplicable",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 1, 9, "NA"));
                },
            ),
            guard_case(
                "un error absoluto que no es |media - objetivo|",
                ld,
                "abs_error no es",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 1, 9, "0.03"));
                },
            ),
            guard_case(
                "un estado que no es ninguno de los dos",
                ld,
                "ajeno",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 4, "pendiente"));
                },
            ),
            guard_case(
                "un bin no aplicable con parejas",
                ld,
                "un bin no aplicable tiene parejas",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 1, 4, "not_applicable"));
                },
            ),
            guard_case(
                "un bin no aplicable con la media distinta de NA",
                ld,
                "un bin no aplicable debe usar NA",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 6, "0.5"));
                },
            ),
            guard_case(
                "un bin no aplicable con el error distinto de NA",
                ld,
                "un bin no aplicable debe usar NA",
                |staged| {
                    staged.edit(LD_PATH, |text| set_cell(text, 0, 9, "0.5"));
                },
            ),
            guard_case(
                "una unidad que publica un bin de menos y da paso a la siguiente",
                ld,
                "publica 3 bins y su perfil declara 4",
                |staged| staged.edit(LD_PATH, |text| remove_row(text, 3)),
            ),
            guard_case(
                "la última unidad que publica un bin de menos",
                ld,
                "publica 3 bins y su perfil declara 4",
                |staged| {
                    staged.edit(LD_PATH, |text| remove_row(text, text.lines().count() - 2));
                },
            ),
            guard_case(
                "el mejor intento publica otros bins fuera de tolerancia",
                F5OracleCause::Attempt,
                "el mejor intento publica bins_outside=",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| set_cell(text, 0, 6, "1"));
                },
            ),
            guard_case(
                "el mejor intento publica otro error máximo de r²",
                F5OracleCause::Attempt,
                "el mejor intento publica bins_outside=",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| set_cell(text, 0, 8, "0.5"));
                },
            ),
            guard_case(
                "el mejor intento publica otra suma de errores de r²",
                F5OracleCause::Attempt,
                "el mejor intento publica bins_outside=",
                |staged| {
                    staged.edit(ATTEMPTS_PATH, |text| set_cell(text, 0, 9, "0.5"));
                },
            ),
        ],
    );
}

/// El documento de verdad reescrito con la línea `index` editada.
fn truth_with(staged: &Staged, index: usize, edit: impl FnOnce(&mut serde_json::Value)) -> String {
    edit_truth_line(&staged.text(TRUTH_PATH), index, edit)
}

/// Las líneas `haplotype_copy` de la verdad, sin su cabecera ni sus genotipos.
fn truth_header_and_copies(text: &str) -> Vec<String> {
    text.lines()
        .filter(|line| !line.contains("\"record_type\":\"genotype\""))
        .map(str::to_owned)
        .collect()
}

/// **El cruce de `f5-founders.tsv` con las copias de la verdad.**
///
/// Las guardas del recorrido acompasado: la forma de cada fila fundadora, el
/// reparto de copias entre las dos fuentes y la lectura de las copias.
#[test]
fn the_founder_walk_refuses_each_broken_property_by_its_own_reason() {
    let published = publish("founder-walk", &wide_fixture());
    let base_truth = String::from_utf8(published.bytes(TRUTH_PATH)).expect("UTF-8");
    let first_copy = first_line_of(&base_truth, "haplotype_copy");
    let last_copy = *lines_of(&base_truth, "haplotype_copy")
        .last()
        .expect("alguna copia");
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "una fila fundadora con un índice de copia fuera de la ploidía",
                F5OracleCause::Assignment,
                "copy_index fuera de 0..ploidy-1",
                |staged| {
                    staged.edit(FOUNDERS_PATH, |text| set_cell(text, 0, 3, "5"));
                },
            ),
            guard_case(
                "una fila fundadora de otra secuencia que la de su bloque",
                F5OracleCause::Assignment,
                "no pertenece a la secuencia de su bloque",
                |staged| {
                    staged.edit(FOUNDERS_PATH, |text| set_cell(text, 0, 2, "chr2"));
                },
            ),
            guard_case(
                "la verdad publica una copia que los fundadores no asignan",
                F5OracleCause::Truth,
                "publica una copia que f5-founders.tsv no asigna",
                |staged| {
                    staged.edit(FOUNDERS_PATH, |text| {
                        let rows = text.lines().count() - 1;
                        remove_row(&remove_row(text, rows - 1), rows - 2)
                    });
                },
            ),
            guard_case(
                "los fundadores asignan una copia que la verdad no publica",
                F5OracleCause::Truth,
                "asigna una copia que truth.jsonl no publica",
                move |staged| {
                    let mut lines: Vec<String> =
                        staged.text(TRUTH_PATH).lines().map(str::to_owned).collect();
                    lines.remove(last_copy);
                    staged.rewrite(TRUTH_PATH, &format!("{}\n", lines.join("\n")));
                },
            ),
            guard_case(
                "una copia que publica un SNP menos que sus bloques asignan",
                F5OracleCause::Truth,
                "sus bloques asignan",
                move |staged| {
                    let text = truth_with(staged, first_copy, |record| {
                        record["segments"][0]["modifications"]
                            .as_array_mut()
                            .expect("lista")
                            .remove(0);
                        record["current_pieces"][0]["snps"]
                            .as_array_mut()
                            .expect("lista")
                            .remove(0);
                        record["history"].as_array_mut().expect("lista").remove(0);
                    });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
            guard_case(
                "una verdad vacía",
                F5OracleCause::Truth,
                "documento vacío",
                |staged| staged.rewrite(TRUTH_PATH, ""),
            ),
            guard_case(
                "una cabecera de verdad sin LF",
                F5OracleCause::Truth,
                "falta el LF final",
                |staged| {
                    staged.edit(TRUTH_PATH, |text| {
                        text.lines().next().expect("cabecera").to_owned()
                    });
                },
            ),
            guard_case(
                "una cabecera de verdad que no es texto",
                F5OracleCause::Truth,
                "UTF-8",
                |staged| {
                    let mut bytes = staged.text(TRUTH_PATH).into_bytes();
                    bytes.insert(1, 0xFF);
                    staged.rewrite_bytes(TRUTH_PATH, &bytes);
                },
            ),
            guard_case(
                "una copia que no es texto",
                F5OracleCause::Truth,
                "UTF-8",
                |staged| {
                    let mut bytes = staged.text(TRUTH_PATH).into_bytes();
                    let after_header =
                        bytes.iter().position(|byte| *byte == b'\n').expect("LF") + 1;
                    bytes.insert(after_header + 1, 0xFF);
                    staged.rewrite_bytes(TRUTH_PATH, &bytes);
                },
            ),
            // SOMBREADA: esta caso dispara la guarda de `TruthCopies::next_copy`,
            // pero el recuento MAN-70 rechaza después el mismo defecto con el mismo
            // texto, de modo que la prueba **no puede demostrar** que muera si esa
            // guarda desapareciera (mutada, sobrevive). Consta en el registro de
            // deudas.
            guard_case(
                "una verdad que acaba en las copias sin LF final",
                F5OracleCause::Truth,
                "falta el LF final",
                |staged| {
                    // Sin genotipos que cierren la sección de copias, el lector
                    // llega al final del fichero mientras las lee.
                    staged.edit(TRUTH_PATH, |text| truth_header_and_copies(text).join("\n"));
                },
            ),
            guard_case(
                "una línea vacía entre las copias",
                F5OracleCause::Truth,
                "línea vacía prohibida",
                |staged| {
                    staged.edit(TRUTH_PATH, |text| {
                        let mut lines: Vec<&str> = text.lines().collect();
                        lines.insert(2, "");
                        format!("{}\n", lines.join("\n"))
                    });
                },
            ),
            guard_case(
                "una copia que no es JSON",
                F5OracleCause::Truth,
                "registro ilegible",
                move |staged| {
                    let text =
                        replace_truth_line(&staged.text(TRUTH_PATH), first_copy, "{ no es JSON");
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
            guard_case(
                "un registro de clase desconocida entre las copias",
                F5OracleCause::Truth,
                "registro sin record_type reconocible",
                move |staged| {
                    let text = truth_with(staged, first_copy, |record| {
                        record["record_type"] = "otra_cosa".into();
                    });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
            guard_case(
                "una cabecera que declara menos subpoblaciones que la declaración",
                F5OracleCause::Truth,
                "declara menos subpoblaciones",
                |staged| {
                    let text = truth_with(staged, 0, |header| {
                        header["populations"].as_array_mut().expect("lista").pop();
                    });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
            guard_case(
                "una cabecera que declara más subpoblaciones que la declaración",
                F5OracleCause::Truth,
                "publica más subpoblaciones",
                |staged| {
                    let text = truth_with(staged, 0, |header| {
                        header["populations"].as_array_mut().expect("lista").push(
                            serde_json::json!({
                                "population_id": "PZ",
                                "individual_count": 1,
                                "ploidy": 2
                            }),
                        );
                    });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
        ],
    );
}

/// La primera fila de muestreo con el modo efectivo dado.
fn first_sampling_row(
    declaration: &mut F5PackageDeclaration,
    mode: F5DeclaredMode,
) -> &mut F5DeclaredSampling {
    declaration
        .sampling
        .iter_mut()
        .find(|row| row.effective_mode == mode)
        .expect("una unidad de ese modo")
}

/// **La declaración: enlaces, subpoblaciones, espectro, muestreo y censo.**
///
/// Corrupciones de lo que la ejecución declara, con el paquete intacto. Cada
/// una cae en una guarda distinta de las que comparten causa.
#[test]
fn the_declaration_refuses_each_broken_term_by_its_own_reason() {
    let published = publish("declaration-terms", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "un enlace de menos",
                F5OracleCause::Link,
                "se declaran 6 enlaces",
                |staged| {
                    staged.declaration.artifacts.pop();
                },
            ),
            guard_case(
                "el enlace de la verdad con otro identificador",
                F5OracleCause::Link,
                "no es el literal de DTC-089",
                |staged| staged.declaration.truth.artifact_id = "otra-cosa".to_owned(),
            ),
            guard_case(
                "el enlace de la verdad con otra clase de artefacto",
                F5OracleCause::Link,
                "no es el literal de DTC-089",
                |staged| staged.declaration.truth.artifact_kind = "otra".to_owned(),
            ),
            guard_case(
                "el enlace de la verdad con otra versión de esquema",
                F5OracleCause::Link,
                "no es el literal de DTC-089",
                |staged| staged.declaration.truth.schema_version = "9".to_owned(),
            ),
            guard_case(
                "el enlace de la verdad con otra versión de proyección",
                F5OracleCause::Link,
                "no es el literal de DTC-089",
                |staged| staged.declaration.truth.projection_version = "otra".to_owned(),
            ),
            guard_case(
                "el enlace de la verdad con otra ruta",
                F5OracleCause::Link,
                "no es el literal de DTC-089",
                |staged| staged.declaration.truth.path = "outputs/otra.jsonl".to_owned(),
            ),
            guard_case(
                "ninguna subpoblación declarada",
                F5OracleCause::Assignment,
                "no se declara ninguna subpoblación",
                |staged| staged.declaration.subpopulations.clear(),
            ),
            guard_case(
                "una banda de espectro de más",
                F5OracleCause::Normalization,
                "bandas de espectro",
                |staged| {
                    let band = staged.declaration.snp_spectrum[0];
                    staged.declaration.snp_spectrum.push(band);
                },
            ),
            guard_case(
                "una banda de espectro con otro mínimo que su auditoría",
                F5OracleCause::Normalization,
                "no es la fila",
                |staged| staged.declaration.snp_spectrum[0].alt_af_min = 0.3,
            ),
            guard_case(
                "una banda de espectro con otro peso que su auditoría",
                F5OracleCause::Normalization,
                "no es la fila",
                |staged| staged.declaration.snp_spectrum[0].weight = 0.5,
            ),
            guard_case(
                "una banda de espectro cuyo máximo es menor que su mínimo",
                F5OracleCause::Normalization,
                "no son intervalos disjuntos y crecientes",
                |staged| staged.declaration.snp_spectrum[0].alt_af_max = 0.1,
            ),
            guard_case(
                "una banda de espectro cuyo máximo pasa de uno",
                F5OracleCause::Normalization,
                "no son intervalos disjuntos y crecientes",
                |staged| staged.declaration.snp_spectrum[0].alt_af_max = 1.5,
            ),
            guard_case(
                "una unidad con dos filas de muestreo",
                F5OracleCause::Sampling,
                "aparece dos veces",
                |staged| {
                    // Se conserva el número de filas: una fila pasa a nombrar la
                    // unidad de la primera, y la suya se queda sin declarar.
                    let (population, block) = {
                        let first = &staged.declaration.sampling[0];
                        (first.population_id.clone(), first.block_id.clone())
                    };
                    let last = staged.declaration.sampling.last_mut().expect("fila");
                    last.population_id = population;
                    last.block_id = block;
                },
            ),
            guard_case(
                "una unidad sin fila de muestreo",
                F5OracleCause::Sampling,
                "no declara modo de muestreo",
                |staged| {
                    staged
                        .declaration
                        .sampling
                        .last_mut()
                        .expect("fila")
                        .block_id = "BLK_INEXISTENTE".to_owned();
                },
            ),
            guard_case(
                "una unidad controlada sin tolerancia efectiva",
                F5OracleCause::Sampling,
                "debe declarar su tolerancia efectiva",
                |staged| {
                    first_sampling_row(&mut staged.declaration, F5DeclaredMode::Controlled)
                        .controlled_max_abs_error_effective = None;
                },
            ),
            guard_case(
                "una tolerancia efectiva distinta de 0.5/C sin tolerancia declarada",
                F5OracleCause::Sampling,
                "debe ser 0.5/C",
                |staged| {
                    let row =
                        first_sampling_row(&mut staged.declaration, F5DeclaredMode::Controlled);
                    row.controlled_max_abs_error_declared = None;
                    row.controlled_max_abs_error_effective = Some(0.0);
                },
            ),
            guard_case(
                "una unidad controlada con F efectivo distinto de cero",
                F5OracleCause::Inbreeding,
                "exige F efectivo igual a cero",
                |staged| staged.declaration.subpopulations[1].inbreeding_f = Some(0.25),
            ),
            guard_case(
                "una fila de F realizado de menos",
                F5OracleCause::Inbreeding,
                "filas de F realizado",
                |staged| {
                    staged.declaration.f_realized.pop();
                },
            ),
            guard_case(
                "un censo declarado que la verdad, con la cabecera igual, no alcanza",
                F5OracleCause::Assignment,
                "el censo declara 3",
                |staged| {
                    // La cabecera y la declaración coinciden en tres individuos y
                    // `f5-founders.tsv` solo trae dos: la coincidencia entre las
                    // dos primeras deja pasar el cruce de censos de la cabecera y
                    // solo el recuento de individuos por unidad lo delata.
                    staged.declaration.subpopulations[0].individual_count = 3;
                    let text = truth_with(staged, 0, |header| {
                        header["populations"][0]["individual_count"] = 3.into();
                    });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
        ],
    );
}

/// **El F efectivo y el espectro de dos bandas, con paquetes que el fixture
/// ancho no puede dar.**
///
/// El fixture ancho tiene una sola banda y mezcla unidades controladas, que
/// exigen F igual a cero antes de que la auditoría de F llegue a mirarlo. Aquí
/// se usan un escenario probabilístico diploide, uno haploide y uno de dos
/// bandas.
#[test]
fn the_effective_f_and_the_spectrum_bands_refuse_each_broken_term() {
    let diploid = publish("f-diploid", &Fixture::default());
    assert_each_guard_fires(
        &diploid,
        vec![
            guard_case(
                "un F efectivo por encima de uno",
                F5OracleCause::Inbreeding,
                "no pertenece a [0,1]",
                |staged| staged.declaration.subpopulations[0].inbreeding_f = Some(1.5),
            ),
            guard_case(
                "un F efectivo negativo",
                F5OracleCause::Inbreeding,
                "no pertenece a [0,1]",
                |staged| staged.declaration.subpopulations[0].inbreeding_f = Some(-0.25),
            ),
            // NO DISCRIMINA: `!value.is_finite()` es redundante con
            // `!(0.0..=1.0).contains(&value)`, que ya es falso para NaN y para los
            // infinitos. Quitar la primera mitad no cambia ningún resultado; este
            // caso solo fija que un NaN se rechaza.
            guard_case(
                "un F efectivo que no es un número",
                F5OracleCause::Inbreeding,
                "no pertenece a [0,1]",
                |staged| staged.declaration.subpopulations[0].inbreeding_f = Some(f64::NAN),
            ),
        ],
    );
    let haploid = publish(
        "f-haploid",
        &Fixture {
            ploidy: 1,
            ..Fixture::default()
        },
    );
    assert_each_guard_fires(
        &haploid,
        vec![guard_case(
            "un F efectivo en una subpoblación haploide",
            F5OracleCause::Inbreeding,
            "F solo se admite con ploidía 2",
            |staged| staged.declaration.subpopulations[0].inbreeding_f = Some(0.1),
        )],
    );
    let two_bands = publish(
        "two-bands",
        &Fixture {
            spectrum: "alt_af_min\talt_af_max\tweight\n0.4\t0.5\t0.5\n0.6\t0.7\t0.5\n",
            ..Fixture::default()
        },
    );
    assert_each_guard_fires(
        &two_bands,
        vec![
            guard_case(
                "dos bandas de espectro que se solapan",
                F5OracleCause::Normalization,
                "no son intervalos disjuntos y crecientes",
                |staged| staged.declaration.snp_spectrum[0].alt_af_max = 0.65,
            ),
            guard_case(
                "dos bandas de espectro que se tocan en un extremo",
                F5OracleCause::Normalization,
                "no son intervalos disjuntos y crecientes",
                |staged| staged.declaration.snp_spectrum[0].alt_af_max = 0.6,
            ),
        ],
    );
}

/// **El recuento haplotípico declarado por bloque.**
///
/// Con distribución declarada, el oráculo rederiva el H de cada unidad y lo
/// cruza con la lista que la declaración trae: aquí, una lista donde una
/// unidad queda sin fila aunque el número de filas sea el correcto.
#[test]
fn a_haplotype_count_list_that_skips_a_unit_is_refused() {
    let published = publish(
        "haplotype-counts",
        &Fixture {
            weights: vec!["0.5", "0.5"],
            haplotype_count_distribution: Some(("2.0", 2, 2)),
            max_haplotype_attempts: 512,
            max_swap_proposals: 2048,
            ..Fixture::default()
        },
    );
    assert_each_guard_fires(
        &published,
        vec![guard_case(
            "dos filas de recuento para el mismo bloque y ninguna para otro",
            F5OracleCause::Haplotype,
            "no se declara recuento haplotípico para",
            |staged| {
                // El número de filas no cambia: la primera pasa a nombrar el bloque
                // de la segunda, y la unidad de la primera se queda sin declarar.
                let counts = &mut staged.declaration.haplotype_counts;
                assert!(counts.len() >= 2, "hacen falta dos unidades");
                counts[0].block_id = counts[1].block_id.clone();
                counts[0].population_id = counts[1].population_id.clone();
            },
        )],
    );
}

// ---------------------------------------------------------------------------
// El paquete de fallo, guarda por guarda
// ---------------------------------------------------------------------------

/// Un paquete de fallo mínimo y válido, escrito a mano: el diagnóstico, el
/// manifiesto que lo acompaña y la declaración que lo sostiene.
///
/// No hace falta ejecutar la cadena productiva: el auditor lee bytes y una
/// declaración, y lo que cada caso necesita es tocar **un** término de uno u
/// otro.
struct FailurePackage {
    directory: TempDir,
    declaration: F5FailureDeclaration,
}

const FAILURE_PATH: &str = "outputs/f5-failure.json";

impl FailurePackage {
    fn new(label: &str) -> Self {
        let directory = TempDir::new(label);
        fs::create_dir_all(directory.path().join("outputs")).expect("outputs");
        fs::write(directory.path().join("manifest.json"), b"{}\n").expect("manifiesto");
        let mut package = Self {
            directory,
            declaration: F5FailureDeclaration {
                code: "GPS-DOMAIN-103".to_owned(),
                stage: "founders".to_owned(),
                scenario_id: "scenario".to_owned(),
                population_id: None,
                block_id: None,
                limits: [8, 32, 256, 65_536, 1_000, 1_000_000, 1_000_000],
                counters: [1, 2, 10, 3],
                best_layout: serde_json::Value::Null,
                best_attempt: serde_json::Value::Null,
                link: F5DeclaredLink {
                    artifact_id: "f5-00-failure-v1".to_owned(),
                    artifact_kind: "f5_failure".to_owned(),
                    schema_version: "1".to_owned(),
                    path: FAILURE_PATH.to_owned(),
                    size_bytes: 0,
                    sha256: String::new(),
                },
            },
        };
        let document = package.document();
        package.write_document(&document);
        package
    }

    /// El diagnóstico que corresponde a la declaración actual.
    fn document(&self) -> serde_json::Value {
        let names = |keys: &[&str], values: &[u64]| {
            keys.iter()
                .zip(values)
                .map(|(key, value)| ((*key).to_owned(), serde_json::Value::from(*value)))
                .collect::<serde_json::Map<_, _>>()
        };
        serde_json::json!({
            "diagnostic_kind": "f5_failure",
            "schema_version": "1",
            "code": self.declaration.code,
            "stage": self.declaration.stage,
            "scenario_id": self.declaration.scenario_id,
            "population_id": self.declaration.population_id,
            "block_id": self.declaration.block_id,
            "limits": names(
                &[
                    "max_layout_attempts",
                    "max_haplotype_attempts",
                    "max_swap_proposals",
                    "max_haplotype_cells",
                    "max_operation_units",
                    "max_working_memory_bytes",
                    "max_output_bytes",
                ],
                &self.declaration.limits,
            ),
            "counters": names(
                &[
                    "layout_attempts_used",
                    "haplotype_attempts_used",
                    "swap_proposals",
                    "swap_accepted",
                ],
                &self.declaration.counters,
            ),
            "best_layout": self.declaration.best_layout,
            "best_attempt": self.declaration.best_attempt,
            "artifacts": [],
        })
    }

    /// Escribe el diagnóstico y **rehace el enlace** con sus bytes.
    fn write_document(&mut self, document: &serde_json::Value) {
        let bytes = serde_json::to_vec(document).expect("serializar");
        self.write_bytes(&bytes);
    }

    fn write_bytes(&mut self, bytes: &[u8]) {
        fs::write(self.directory.path().join(FAILURE_PATH), bytes).expect("diagnóstico");
        self.declaration.link.size_bytes = bytes.len() as u64;
        self.declaration.link.sha256 = sha256(bytes);
    }

    fn audit(&self) -> Result<(), F5OracleRejection> {
        audit_f5_failure_package(self.directory.path(), &self.declaration)
    }
}

/// Una corrupción del paquete de fallo y la guarda exacta que debe cazarla.
struct FailureCase {
    name: &'static str,
    cause: F5OracleCause,
    detail: &'static str,
    corrupt: Box<dyn Fn(&mut FailurePackage)>,
}

fn failure_case(
    name: &'static str,
    cause: F5OracleCause,
    detail: &'static str,
    corrupt: impl Fn(&mut FailurePackage) + 'static,
) -> FailureCase {
    FailureCase {
        name,
        cause,
        detail,
        corrupt: Box::new(corrupt),
    }
}

/// Edita el diagnóstico y lo reescribe con su enlace al día.
fn edit_failure_document(package: &mut FailurePackage, edit: impl FnOnce(&mut serde_json::Value)) {
    let mut document = package.document();
    edit(&mut document);
    package.write_document(&document);
}

/// **El auditor del paquete fallido, guarda por guarda.**
///
/// Se ejercita sobre un paquete de fallo escrito a mano y **válido**, al que
/// cada caso le rompe un solo término del diagnóstico, de la declaración o del
/// árbol. Solo dos casos ya estaban cubiertos por el orquestador real; los
/// demás no se disparaban nunca.
#[test]
fn the_failure_package_auditor_refuses_each_broken_term_by_its_own_reason() {
    FailurePackage::new("failure-intact")
        .audit()
        .expect("el paquete de fallo íntegro se acepta");
    let cases = vec![
        failure_case(
            "un código fuera del catálogo cerrado",
            F5OracleCause::ByteContract,
            "no pertenece al catálogo cerrado",
            |package| package.declaration.code = "GPS-XXX-999".to_owned(),
        ),
        failure_case(
            "una etapa que no es ninguna de las cinco",
            F5OracleCause::ByteContract,
            "no es una de las cinco etapas",
            |package| package.declaration.stage = "otra".to_owned(),
        ),
        failure_case(
            "una clase de diagnóstico que no es una cadena",
            F5OracleCause::ByteContract,
            "falta o no es cadena",
            |package| {
                edit_failure_document(package, |document| document["diagnostic_kind"] = 3.into())
            },
        ),
        failure_case(
            "un diagnóstico que no es JSON",
            F5OracleCause::ByteContract,
            "no es un documento JSON legible",
            |package| package.write_bytes(b"{ no es JSON"),
        ),
        failure_case(
            "un diagnóstico cuya raíz no es un objeto",
            F5OracleCause::ByteContract,
            "la raíz no es un objeto",
            |package| package.write_bytes(b"[1, 2]"),
        ),
        failure_case(
            "unos límites que no son un objeto",
            F5OracleCause::ByteContract,
            "falta o no es objeto",
            |package| edit_failure_document(package, |document| document["limits"] = 3.into()),
        ),
        failure_case(
            "unos límites con otra clave",
            F5OracleCause::ByteContract,
            "el objeto cerrado exige",
            |package| {
                edit_failure_document(package, |document| {
                    let limits = document["limits"].as_object_mut().expect("objeto");
                    let value = limits.remove("max_output_bytes").expect("clave");
                    limits.insert("otra_clave".to_owned(), value);
                });
            },
        ),
        failure_case(
            "un límite que no es un entero",
            F5OracleCause::ByteContract,
            "no es un u64",
            |package| {
                edit_failure_document(package, |document| {
                    document["limits"]["max_layout_attempts"] = "ocho".into();
                });
            },
        ),
        failure_case(
            "un objeto opcional que no es null ni un objeto, igual en los dos lados",
            F5OracleCause::ByteContract,
            "null u objeto cerrado",
            |package| {
                // Coinciden el diagnóstico y la declaración, de modo que la
                // igualdad entre los dos no lo caza y solo el contrato de forma
                // lo hace.
                package.declaration.best_layout = serde_json::json!("cadena");
                let document = package.document();
                package.write_document(&document);
            },
        ),
        failure_case(
            "más intentos de layout que su límite",
            F5OracleCause::ResourceBound,
            "layout_attempts_used=9 excede",
            |package| {
                package.declaration.counters[0] = 9;
                let document = package.document();
                package.write_document(&document);
            },
        ),
        failure_case(
            "más intentos haplotípicos que su límite",
            F5OracleCause::ResourceBound,
            "haplotype_attempts_used=33 excede",
            |package| {
                package.declaration.counters[1] = 33;
                let document = package.document();
                package.write_document(&document);
            },
        ),
        failure_case(
            "una cota de propuestas que desborda u64",
            F5OracleCause::ResourceBound,
            "la cota de propuestas desborda",
            |package| {
                let huge = 1_u64 << 33;
                package.declaration.limits[1] = huge;
                package.declaration.limits[2] = huge;
                package.declaration.counters[1] = huge;
                let document = package.document();
                package.write_document(&document);
            },
        ),
        failure_case(
            "más propuestas aceptadas que hechas",
            F5OracleCause::Attempt,
            "se aceptan más propuestas de las que se hicieron",
            |package| {
                package.declaration.counters[2] = 1;
                package.declaration.counters[3] = 2;
                let document = package.document();
                package.write_document(&document);
            },
        ),
        failure_case(
            "un enlace que declara otro identificador",
            F5OracleCause::Link,
            "el enlace declara",
            |package| package.declaration.link.artifact_id = "otro-v1".to_owned(),
        ),
        failure_case(
            "un enlace simbólico dentro de la carga útil",
            F5OracleCause::Link,
            "no es un fichero regular ni un directorio",
            |package| {
                std::os::unix::fs::symlink(
                    package.directory.path().join("manifest.json"),
                    package.directory.path().join("outputs/enlace"),
                )
                .expect("enlace simbólico");
            },
        ),
    ];
    for case in cases {
        let mut package = FailurePackage::new("failure-case");
        (case.corrupt)(&mut package);
        let rejection = package
            .audit()
            .err()
            .unwrap_or_else(|| panic!("«{}» pasó inadvertida", case.name));
        let detail = detail_of(&rejection);
        assert_eq!(
            rejection.cause(),
            case.cause,
            "«{}» murió por {:?} ({detail}) y le corresponde {:?}",
            case.name,
            rejection.cause(),
            case.cause
        );
        assert!(
            detail.contains(case.detail),
            "«{}» se rechazó por otra razón: {detail}",
            case.name
        );
    }
}

/// Un directorio que el auditor no puede recorrer se rechaza, en vez de darse
/// por vacío.
///
/// La prueba quita los permisos del subdirectorio, de modo que **solo puede
/// ejercitar la guarda si se ejecuta sin privilegios**: con `root`, `read_dir`
/// sigue funcionando y la prueba lo dice y no afirma nada. La batería del
/// proyecto corre como usuario normal. Si el proceso muriera entre quitar y
/// restaurar los permisos, quedaría en el directorio temporal un subdirectorio
/// sin permisos; no toca el repositorio.
#[test]
fn an_unreadable_directory_in_a_failure_package_is_refused() {
    use std::os::unix::fs::PermissionsExt;
    let package = FailurePackage::new("failure-unreadable");
    let hidden = package.directory.path().join("outputs/oculto");
    fs::create_dir(&hidden).expect("subdirectorio");
    fs::set_permissions(&hidden, fs::Permissions::from_mode(0o000)).expect("sin permisos");
    let result = package.audit();
    let readable_anyway = fs::read_dir(&hidden).is_ok();
    // Se restauran los permisos antes de cualquier aserción: sin ello, un fallo
    // deja un directorio que ni la limpieza puede borrar.
    fs::set_permissions(&hidden, fs::Permissions::from_mode(0o755)).expect("permisos");
    if readable_anyway {
        eprintln!("ejecutada con privilegios: no se puede ejercitar la guarda");
        return;
    }
    let rejection = result.expect_err("un directorio ilegible no puede darse por vacío");
    assert_eq!(rejection.cause(), F5OracleCause::ArtifactMissing);
    assert!(
        detail_of(&rejection).contains("no se pudo recorrer"),
        "{}",
        detail_of(&rejection)
    );
}

/// Inserta en una lista JSON de la copia una réplica de su **primera** entrada
/// con otra posición, en el índice dado.
fn duplicate_first_entry_at(list: &mut serde_json::Value, at: usize, position: u64) {
    let array = list.as_array_mut().expect("lista");
    let mut duplicate = array[0].clone();
    duplicate["position"] = position.into();
    array.insert(at, duplicate);
}

/// Añade a un grupo de genotipos un **locus más**, en un sitio que ninguna
/// copia lleva, y ajusta el recuento de la cabecera.
///
/// Se clona la última fila de cada individuo del último sitio del grupo y se
/// deja el nuevo sitio sin portadores alternativos: el registro queda
/// coherente consigo mismo y con sus copias, de modo que solo lo delata lo que
/// los otros ficheros dicen del reparto físico. `start` es la coordenada
/// 0-based del nuevo locus.
fn with_extra_locus(
    text: &str,
    population: &str,
    block: &str,
    new_site: &str,
    start: u64,
) -> String {
    let mut values = truth_values(text);
    let in_group = |value: &serde_json::Value| {
        value["record_type"] == "genotype"
            && value["f5_locus"]["population_id"] == population
            && value["f5_locus"]["block_id"] == block
    };
    let members: Vec<usize> = (0..values.len())
        .filter(|index| in_group(&values[*index]))
        .collect();
    let last_site = values[*members.last().expect("un grupo")]["f5_locus"]["site_id"].clone();
    let template: Vec<serde_json::Value> = members
        .iter()
        .filter(|index| values[**index]["f5_locus"]["site_id"] == last_site)
        .map(|index| values[*index].clone())
        .collect();
    let inserted = template.len();
    let mut extra = Vec::new();
    for mut record in template {
        let alternate = record["f5_locus"]["alt"].as_str().expect("alt").to_owned();
        let reference_index = record["alleles"]
            .as_array()
            .expect("alelos")
            .iter()
            .position(|allele| allele["kind"] == "reference")
            .expect("alelo de referencia");
        let ploidy = record["carriers"].as_array().expect("portadores").len();
        for carrier in record["carriers"].as_array_mut().expect("portadores") {
            carrier["allele_index"] = reference_index.into();
        }
        let alleles = record["alleles"].as_array().expect("alelos").len();
        record["allele_dosages"] = serde_json::Value::Array(
            (0..alleles)
                .map(|position| {
                    serde_json::Value::from(if position == reference_index {
                        ploidy as u64
                    } else {
                        0
                    })
                })
                .collect(),
        );
        record["f5_locus"]["site_id"] = new_site.into();
        record["locus"]["start"] = start.into();
        record["locus"]["end"] = (start + 1).into();
        record["case_id"] = oracle_case_id(
            population,
            record["individual_id"].as_str().expect("individuo"),
            record["locus"]["sequence_id"].as_str().expect("secuencia"),
            start + 1,
            alternate.chars().next().expect("base"),
        )
        .into();
        extra.push(record);
    }
    let at = *members.last().expect("un grupo") + 1;
    for (offset, record) in extra.into_iter().enumerate() {
        values.insert(at + offset, record);
    }
    let genotypes = values[0]["counts"]["genotypes"].as_u64().expect("recuento");
    values[0]["counts"]["genotypes"] = (genotypes + inserted as u64).into();
    truth_document(&values)
}

/// **Repetir un sitio o una posición dentro del documento de verdad.**
///
/// Las dos guardas exigen un documento que el productor jamás escribiría y que
/// sigue siendo coherente consigo mismo en todo lo demás; con un documento
/// corriente otra comprobación caza antes la discrepancia.
#[test]
fn the_recount_refuses_a_repeated_site_and_a_repeated_position() {
    let published = publish("truth-repeats", &wide_fixture());
    let original = String::from_utf8(published.bytes(TRUTH_PATH)).expect("UTF-8");
    let base = edit_truth_line(&original, 0, |_| {});
    let first_copy = first_line_of(&base, "haplotype_copy");
    let block = truth_values(&base)[lines_of(&base, "genotype")[0]]["f5_locus"]["block_id"]
        .as_str()
        .expect("bloque")
        .to_owned();
    let population = "PA";
    let taken = truth_values(&base)[lines_of(&base, "genotype")[0]]["locus"]["start"]
        .as_u64()
        .expect("inicio");
    recount_rejects_each(
        "truth-repeats-stage",
        &base,
        &[
            (
                "un sitio que aparece dos veces en la misma copia",
                "un sitio aparece dos veces en la misma copia",
                edit_truth_line(&base, first_copy, |record| {
                    // Las posiciones 0-based de la copia dejan un hueco: la réplica
                    // del primer SNP se coloca en él, de modo que el orden por
                    // posición sigue siendo estricto y el sitio se repite.
                    let positions: Vec<u64> = record["segments"][0]["modifications"]
                        .as_array()
                        .expect("lista")
                        .iter()
                        .map(|entry| entry["position"].as_u64().expect("posición"))
                        .collect();
                    let gap = positions
                        .windows(2)
                        .position(|pair| pair[0] + 1 < pair[1])
                        .expect("un hueco entre dos SNP de la copia");
                    let position = positions[gap] + 1;
                    duplicate_first_entry_at(
                        &mut record["segments"][0]["modifications"],
                        gap + 1,
                        position,
                    );
                    duplicate_first_entry_at(
                        &mut record["current_pieces"][0]["snps"],
                        gap + 1,
                        position,
                    );
                    duplicate_first_entry_at(&mut record["history"], gap + 1, position);
                }),
            ),
            (
                "dos loci de la misma subpoblación en la misma posición",
                "publica dos loci en",
                with_extra_locus(
                    &base,
                    population,
                    &block,
                    "SITE_ZZZZZZZZZZZZZZZZZZZZZZZZZZ",
                    taken,
                ),
            ),
        ],
    );
    // Control: el mismo locus de más, en una posición que nadie ocupa, es un
    // documento aceptable para el recuento. Sin este control, la prueba de arriba
    // podría estar cayendo por cualquier otro defecto del locus fabricado.
    let directory = TempDir::new("truth-repeats-control");
    let path = directory.path().join("truth.jsonl");
    fs::write(&path, &base).expect("verdad íntegra");
    let intact_loci = recount_f5_man70(&path).expect("íntegra").loci().len();
    fs::write(
        &path,
        with_extra_locus(
            &base,
            population,
            &block,
            "SITE_ZZZZZZZZZZZZZZZZZZZZZZZZZZ",
            taken + 90,
        ),
    )
    .expect("verdad con un locus más");
    let recount = recount_f5_man70(&path).expect("un locus más en una posición libre se reconta");
    assert_eq!(
        recount.loci().len(),
        intact_loci + 1,
        "el control tiene que añadir exactamente un locus"
    );
}

/// Reescribe **todas** las líneas de genotipo de un sitio con `edit`.
fn edit_genotypes_of_site(
    text: &str,
    site_id: &str,
    edit: impl Fn(&mut serde_json::Value),
) -> String {
    let mut values = truth_values(text);
    let mut touched = 0_usize;
    for value in &mut values {
        if value["record_type"] == "genotype" && value["f5_locus"]["site_id"] == site_id {
            edit(value);
            touched += 1;
        }
    }
    assert!(touched > 0, "el sitio {site_id} no tiene genotipos");
    truth_document(&values)
}

/// **La verdad recontada contra el reparto físico de `f5-sites.tsv`.**
///
/// El recuento MAN-70 lee solo `truth.jsonl`; la auditoría lo cruza después con
/// los sitios que los TSV publican. Cada caso cambia un campo del locus en el
/// documento de verdad —de forma coherente consigo mismo, recalculando el
/// `case_id` cuando lo necesita— y deja intacto el reparto físico.
#[test]
fn the_recounted_loci_must_be_the_sites_the_tsv_files_publish() {
    let published = publish("recount-vs-sites", &wide_fixture());
    let base = edit_truth_line(
        &String::from_utf8(published.bytes(TRUTH_PATH)).expect("UTF-8"),
        0,
        |_| {},
    );
    let first_genotype = truth_values(&base)[lines_of(&base, "genotype")[0]].clone();
    let site_id = first_genotype["f5_locus"]["site_id"]
        .as_str()
        .expect("sitio")
        .to_owned();
    let last_group_block = truth_values(&base)
        [*lines_of(&base, "genotype").last().expect("genotipo")]["f5_locus"]["block_id"]
        .as_str()
        .expect("bloque")
        .to_owned();
    let last_population = truth_values(&base)
        [*lines_of(&base, "genotype").last().expect("genotipo")]["f5_locus"]["population_id"]
        .as_str()
        .expect("población")
        .to_owned();
    let recount_cause = F5OracleCause::Man70;
    let not_the_sites = "no es el de f5-sites.tsv";
    let with_site = site_id.clone();
    let with_block = last_group_block.clone();
    let with_population = last_population.clone();
    assert_each_guard_fires(
        &published,
        vec![
            guard_case(
                "la base de referencia de un sitio distinta de la de f5-sites.tsv",
                recount_cause,
                not_the_sites,
                move |staged| {
                    let text =
                        edit_genotypes_of_site(&staged.text(TRUTH_PATH), &with_site, |record| {
                            let reference =
                                record["f5_locus"]["ref"].as_str().expect("ref").to_owned();
                            let alternate =
                                record["f5_locus"]["alt"].as_str().expect("alt").to_owned();
                            record["f5_locus"]["ref"] = other_base(&reference, &alternate).into();
                        });
                    staged.rewrite(TRUTH_PATH, &text);
                },
            ),
            guard_case(
                "el alelo alternativo de un sitio, solo en la verdad, distinto del de f5-sites.tsv",
                recount_cause,
                not_the_sites,
                {
                    let site = site_id.clone();
                    move |staged| {
                        let text =
                            edit_genotypes_of_site(&staged.text(TRUTH_PATH), &site, |record| {
                                let reference =
                                    record["f5_locus"]["ref"].as_str().expect("ref").to_owned();
                                let alternate =
                                    record["f5_locus"]["alt"].as_str().expect("alt").to_owned();
                                let replacement = other_base(&reference, &alternate);
                                record["f5_locus"]["alt"] = replacement.clone().into();
                                for allele in record["alleles"].as_array_mut().expect("alelos") {
                                    if allele["kind"] == "snp" {
                                        allele["base"] = replacement.clone().into();
                                    }
                                }
                                record["case_id"] = oracle_case_id(
                                    record["f5_locus"]["population_id"]
                                        .as_str()
                                        .expect("población"),
                                    record["individual_id"].as_str().expect("individuo"),
                                    record["locus"]["sequence_id"].as_str().expect("secuencia"),
                                    record["locus"]["start"].as_u64().expect("inicio") + 1,
                                    replacement.chars().next().expect("base"),
                                )
                                .into();
                            });
                        staged.rewrite(TRUTH_PATH, &text);
                    }
                },
            ),
            guard_case(
                "la posición de un sitio, solo en la verdad, distinta de la de f5-sites.tsv",
                recount_cause,
                not_the_sites,
                {
                    let site = site_id.clone();
                    move |staged| {
                        let text =
                            edit_genotypes_of_site(&staged.text(TRUTH_PATH), &site, |record| {
                                let start = 90_u64;
                                record["locus"]["start"] = start.into();
                                record["locus"]["end"] = (start + 1).into();
                                record["case_id"] = oracle_case_id(
                                    record["f5_locus"]["population_id"]
                                        .as_str()
                                        .expect("población"),
                                    record["individual_id"].as_str().expect("individuo"),
                                    record["locus"]["sequence_id"].as_str().expect("secuencia"),
                                    start + 1,
                                    record["f5_locus"]["alt"]
                                        .as_str()
                                        .expect("alt")
                                        .chars()
                                        .next()
                                        .expect("base"),
                                )
                                .into();
                            });
                        staged.rewrite(TRUTH_PATH, &text);
                    }
                },
            ),
            guard_case(
                "el bloque del último grupo de genotipos distinto del de f5-sites.tsv",
                recount_cause,
                not_the_sites,
                move |staged| {
                    let mut values = truth_values(&staged.text(TRUTH_PATH));
                    for value in &mut values {
                        if value["record_type"] == "genotype"
                            && value["f5_locus"]["block_id"] == with_block.as_str()
                            && value["f5_locus"]["population_id"] == with_population.as_str()
                        {
                            value["f5_locus"]["block_id"] = "BLK_ZZZZZZZZZZZZZZZZZZZZZZZZZZ".into();
                        }
                    }
                    staged.rewrite(TRUTH_PATH, &truth_document(&values));
                },
            ),
            guard_case(
                "un locus más en la verdad que sitios hay en los TSV",
                recount_cause,
                "la verdad reconta",
                {
                    let block = last_group_block.clone();
                    let population = last_population.clone();
                    move |staged| {
                        let text = with_extra_locus(
                            &staged.text(TRUTH_PATH),
                            &population,
                            &block,
                            "SITE_ZZZZZZZZZZZZZZZZZZZZZZZZZZ",
                            90,
                        );
                        staged.rewrite(TRUTH_PATH, &text);
                    }
                },
            ),
        ],
    );
}

/// El mismo cruce, cuando lo único que difiere es la **subpoblación**.
///
/// Con dos subpoblaciones del mismo censo y los mismos bloques, quitar el
/// grupo de la primera desplaza el cursor a los loci de la segunda: el bloque,
/// el sitio y el censo coinciden y solo la subpoblación delata el
/// desplazamiento.
#[test]
fn a_recounted_locus_of_another_subpopulation_is_refused() {
    let published = publish(
        "recount-population",
        &Fixture {
            subpopulations: vec![Subpopulation::new("PA", 1), Subpopulation::new("PB", 1)],
            ..Fixture::default()
        },
    );
    assert_each_guard_fires(
        &published,
        vec![guard_case(
            "los genotipos de la primera subpoblación ausentes",
            F5OracleCause::Man70,
            "no es el de f5-sites.tsv",
            |staged| {
                let mut values = truth_values(&staged.text(TRUTH_PATH));
                let before = values.len();
                values.retain(|value| {
                    !(value["record_type"] == "genotype"
                        && value["f5_locus"]["population_id"] == "PA")
                });
                let removed = (before - values.len()) as u64;
                assert!(removed > 0, "la primera subpoblación tiene genotipos");
                let genotypes = values[0]["counts"]["genotypes"].as_u64().expect("recuento");
                values[0]["counts"]["genotypes"] = (genotypes - removed).into();
                staged.rewrite(TRUTH_PATH, &truth_document(&values));
            },
        )],
    );
}

/// Un artefacto que existe pero que no se puede leer se rechaza por su causa.
#[test]
fn an_artifact_that_is_a_directory_cannot_be_measured() {
    let published = publish("artifact-directory", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![guard_case(
            "un artefacto que es un directorio",
            F5OracleCause::ArtifactMissing,
            "os error 21",
            |staged| {
                // `File::open` abre un directorio; la lectura es la que falla.
                let path = staged.root.join(LAYOUT_PATH);
                fs::remove_file(&path).expect("artefacto retirado");
                fs::create_dir(&path).expect("directorio en su lugar");
            },
        )],
    );
}

/// Una unidad controlada sin ninguna copia no tiene cuota que auditar.
///
/// Se declara una subpoblación de **cero individuos**, coherente en la
/// declaración, en la cabecera de la verdad y en los fundadores: el censo por
/// unidad se cumple y la única guarda que queda es la de la cuota.
#[test]
fn a_controlled_unit_without_copies_has_no_quota() {
    let published = publish("controlled-empty", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![guard_case(
            "una subpoblación controlada de cero individuos",
            F5OracleCause::Sampling,
            "sin copias no tiene cuota",
            |staged| {
                staged.declaration.subpopulations[1].individual_count = 0;
                staged.edit(FOUNDERS_PATH, |text| {
                    let mut lines = text.lines();
                    let header = lines.next().expect("cabecera");
                    let kept: Vec<&str> = lines.filter(|line| !line.starts_with("PB\t")).collect();
                    format!("{header}\n{}\n", kept.join("\n"))
                });
                let mut values = truth_values(&staged.text(TRUTH_PATH));
                let before = values.len();
                values.retain(|value| {
                    !(value["record_type"] == "haplotype_copy"
                        && value["founder_membership"]["population_id"] == "PB")
                });
                let removed = (before - values.len()) as u64;
                assert!(removed > 0, "la subpoblación PB tiene copias");
                let copies = values[0]["counts"]["copies"].as_u64().expect("recuento");
                values[0]["counts"]["copies"] = (copies - removed).into();
                values[0]["populations"][1]["individual_count"] = 0.into();
                staged.rewrite(TRUTH_PATH, &truth_document(&values));
            },
        )],
    );
}

/// **Dos copias con la misma identidad en subpoblaciones distintas.**
///
/// La clave del orden de copias tiene cinco campos, con la subpoblación en
/// segundo lugar; la identidad que entra en el mapa de copias tiene cuatro,
/// sin ella. Dos subpoblaciones de un individuo cada una, con el mismo
/// identificador de individuo en las copias de la segunda, hacen crecer
/// estrictamente el orden y repiten la identidad: es la única defensa del mapa.
#[test]
fn two_subpopulations_sharing_an_individual_identifier_cannot_share_a_copy_identity() {
    let published = publish(
        "shared-individual",
        &Fixture {
            subpopulations: vec![Subpopulation::new("PA", 1), Subpopulation::new("PB", 1)],
            ..Fixture::default()
        },
    );
    let base = edit_truth_line(
        &String::from_utf8(published.bytes(TRUTH_PATH)).expect("UTF-8"),
        0,
        |_| {},
    );
    let copies = lines_of(&base, "haplotype_copy");
    let first_individual = truth_values(&base)[copies[0]]["identity"]["individual_id"]
        .as_str()
        .expect("individuo")
        .to_owned();
    let mut values = truth_values(&base);
    let mut renamed = 0;
    for index in &copies {
        if values[*index]["founder_membership"]["population_id"] == "PB" {
            values[*index]["identity"]["individual_id"] = first_individual.clone().into();
            renamed += 1;
        }
    }
    assert!(renamed > 0, "la segunda subpoblación tiene copias");
    recount_rejects_each(
        "shared-individual-stage",
        &base,
        &[(
            "el mismo individuo, secuencia y fase en dos subpoblaciones",
            "una copia aparece dos veces",
            truth_document(&values),
        )],
    );
}

/// El orden de copias es **estricto**: dos copias consecutivas con exactamente
/// la misma clave se rechazan por el orden, no por otra guarda posterior.
///
/// La réplica lleva otro `founder_copy_id`, de modo que si la comparación fuese
/// `>` en vez de `>=` la copia pasaría el orden y caería por la del mapa de
/// copias, con otro texto.
#[test]
fn two_consecutive_copies_with_the_same_key_break_the_order() {
    let published = publish("repeated-copy", &wide_fixture());
    let base = edit_truth_line(
        &String::from_utf8(published.bytes(TRUTH_PATH)).expect("UTF-8"),
        0,
        |_| {},
    );
    let first = first_line_of(&base, "haplotype_copy");
    let mut values = truth_values(&base);
    let mut twin = values[first].clone();
    twin["founder_membership"]["founder_copy_id"] = "FCP_REPETIDA".into();
    values.insert(first + 1, twin);
    // El recuento de copias de la cabecera acompaña al documento.
    values[0]["counts"]["copies"] =
        (values[0]["counts"]["copies"].as_u64().expect("recuento") + 1).into();
    let document = truth_document(&values);
    recount_rejects_each(
        "repeated-copy-stage",
        &base,
        &[(
            "dos copias consecutivas con la misma clave",
            "las copias no llegan por referencia",
            document,
        )],
    );
}

/// Un bloque que empieza en la coordenada cero no es un bloque: las
/// coordenadas del layout son de base 1.
#[test]
fn a_block_starting_at_coordinate_zero_is_refused() {
    let published = publish("layout-zero", &wide_fixture());
    assert_each_guard_fires(
        &published,
        vec![guard_case(
            "un bloque de longitud correcta que empieza en cero",
            F5OracleCause::BlockLayout,
            "no satisface length_bp=end-start+1",
            |staged| {
                // 0..2 mide tres bases: `start > end` y la longitud no lo delatan,
                // solo la coordenada cero.
                staged.edit(LAYOUT_PATH, |text| {
                    map_row(text, 0, |columns| {
                        columns[2] = "0".to_owned();
                        columns[3] = "2".to_owned();
                    })
                });
            },
        )],
    );
}

// ---------------------------------------------------------------------------
// Sitios indel (DTC-107): el oráculo rederiva clase, forma y longitud
// ---------------------------------------------------------------------------

/// Bloques de 30 bases con gaps de 3: cada sitio que no es el último deja dos
/// bases libres detrás, de modo que caben deleciones de una y de dos bases, y
/// la mitad de los sitios sortea clase indel.
fn indel_fixture<'a>() -> Fixture<'a> {
    Fixture {
        block_count: 4,
        block_length: 30,
        gap: 3,
        slack: 2,
        bins: vec![(1, 29, 1.0, 0.05)],
        max_haplotype_attempts: 64,
        max_swap_proposals: 1024,
        indel_sites: Some(
            r#"{"site_fraction":0.5,"insertion_fraction":0.5,"length_geometric_p":0.3,"max_length":6}"#,
        ),
        ..Fixture::default()
    }
}

/// Auditoría con causa **y** detalle: la causa sola no basta, porque casi
/// todos los rechazos de este corpus son `Site` o `Truth`.
fn audit_with_detail(staged: &Staged) -> Result<(), (F5OracleCause, String)> {
    audit_f5_package(&staged.root, &staged.declaration)
        .map(|_| ())
        .map_err(|rejection| {
            (
                rejection.cause(),
                rejection
                    .diagnostic()
                    .context()
                    .get("detail")
                    .cloned()
                    .unwrap_or_default(),
            )
        })
}

/// La primera fila de `f5-sites.tsv` cuyos `ref`/`alt` cumplen la condición.
fn site_row(text: &str, condition: impl Fn(&str, &str) -> bool) -> usize {
    text.lines()
        .skip(1)
        .position(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            condition(columns[5], columns[6])
        })
        .expect("una fila de sitio que cumple la condición")
}

/// La primera línea de la verdad que cumple la condición.
fn truth_line(text: &str, condition: impl Fn(&serde_json::Value) -> bool) -> usize {
    text.lines()
        .position(|line| condition(&serde_json::from_str(line).expect("línea JSON")))
        .expect("una línea de la verdad que cumple la condición")
}

fn is_insertion_copy(value: &serde_json::Value) -> bool {
    value["record_type"] == "haplotype_copy"
        && value["current_pieces"]
            .as_array()
            .is_some_and(|pieces| pieces.iter().any(|piece| piece["kind"] == "inserted"))
}

/// La deleción de una copia que puede alargarse una base sin alcanzar el
/// ancla de la modificación siguiente: así solo la reconstrucción de los
/// fragmentos vigentes puede notar que se alargó.
fn extendable_deletion(value: &serde_json::Value) -> Option<usize> {
    if value["record_type"] != "haplotype_copy" {
        return None;
    }
    let modifications = value["segments"][0]["modifications"].as_array()?;
    let anchor = |modification: &serde_json::Value| match modification["kind"].as_str() {
        Some("snp") => modification["position"]
            .as_u64()
            .map(|position| position + 1),
        Some("insertion") => modification["point"].as_u64(),
        _ => modification["start"].as_u64(),
    };
    (0..modifications.len()).find(|index| {
        modifications[*index]["kind"] == "deletion"
            && modifications.get(index + 1).is_none_or(|next| {
                anchor(next).expect("ancla")
                    > modifications[*index]["end"].as_u64().expect("fin") + 1
            })
    })
}

fn last_deletion_copy(value: &serde_json::Value) -> bool {
    extendable_deletion(value).is_some()
}

/// El índice de la primera modificación de una clase en una copia.
fn modification_index(value: &serde_json::Value, kind: &str) -> usize {
    value["segments"][0]["modifications"]
        .as_array()
        .expect("modificaciones")
        .iter()
        .position(|modification| modification["kind"] == kind)
        .expect("una modificación de la clase pedida")
}

/// Una base canónica distinta de la dada.
fn another_base_char(base: char) -> char {
    ['A', 'C', 'G', 'T']
        .into_iter()
        .find(|candidate| *candidate != base)
        .expect("otra base")
}

/// **Cada corrupción de un paquete con sitios indel muere por su causa y su
/// motivo** (paso F2.2.38).
///
/// El paquete de partida se acepta entero. Cada fila muta los bytes de un
/// artefacto —rehaciendo su enlace, para que la huella no la delate— o la
/// declaración, y exige el motivo exacto. Las de `f5-sites.tsv` las juzga la
/// rederivación contra la referencia: una deleción alargada una base es la
/// mutación de la longitud que el plan pide, vista desde los bytes; la del
/// productor se ejecuta aparte, mutando el código. Las de la verdad las juzga
/// la reconstrucción de los fragmentos vigentes y el recuento.
#[test]
#[allow(clippy::too_many_lines)]
fn every_indel_corruption_dies_of_its_own_cause_and_reason() {
    let published = publish("indel-corpus", &indel_fixture());
    let pristine = Staged::new(&published, "indel-corpus-pristine");
    audit_with_detail(&pristine).expect("el paquete con sitios indel es válido");
    let sites = pristine.text(SITES_PATH);
    let truth = pristine.text(TRUTH_PATH);
    drop(pristine);

    let deletion = site_row(&sites, |reference, alternate| {
        reference.len() > 1 && alternate.len() == 1
    });
    let insertion = site_row(&sites, |reference, alternate| {
        reference.len() == 1 && alternate.len() > 1
    });
    let snp = site_row(&sites, |reference, alternate| {
        reference.len() == 1 && alternate.len() == 1
    });
    let insertion_alt = cell(&sites, insertion, 6);
    let snp_ref = cell(&sites, snp, 5);
    let snp_alt = cell(&sites, snp, 6);
    let mut changed_last = insertion_alt.clone();
    let last = changed_last.pop().expect("ALT");
    changed_last.push(another_base_char(last));

    let inserted_copy = truth_line(&truth, is_insertion_copy);
    let deleted_copy = truth_line(&truth, last_deletion_copy);
    let insertion_genotype = truth_line(&truth, |value| {
        value["record_type"] == "genotype" && value["alleles"][1]["kind"] == "insertion"
    });
    let deletion_genotype = truth_line(&truth, |value| {
        value["record_type"] == "genotype" && value["alleles"][1]["kind"] == "deletion"
    });

    let byte_cases: Vec<(&str, &str, F5OracleCause, &str, String)> = vec![
        (
            "deleción alargada una base",
            SITES_PATH,
            F5OracleCause::Site,
            "su clase, forma y longitud normativas dan",
            set_cell(
                &sites,
                deletion,
                5,
                &format!("{}A", cell(&sites, deletion, 5)),
            ),
        ),
        (
            "inserción con otra última base",
            SITES_PATH,
            F5OracleCause::Site,
            "su clase, forma y longitud normativas dan",
            set_cell(&sites, insertion, 6, &changed_last),
        ),
        (
            "REF de un SNP que no es la referencia",
            SITES_PATH,
            F5OracleCause::Site,
            "en su ancla",
            set_cell(&sites, snp, 5, &other_base(&snp_ref, &snp_alt)),
        ),
        (
            "alelo con una base no canónica",
            SITES_PATH,
            F5OracleCause::Site,
            "no es un alelo anclado canónico",
            set_cell(&sites, insertion, 6, &format!("{insertion_alt}N")),
        ),
        (
            "inserción cuyo ancla no es la de REF",
            SITES_PATH,
            F5OracleCause::Site,
            "que no es un SNP ni un indel anclado",
            set_cell(
                &sites,
                insertion,
                6,
                &format!(
                    "{}{}",
                    another_base_char(insertion_alt.chars().next().expect("ancla")),
                    &insertion_alt[1..]
                ),
            ),
        ),
        (
            "deleción alargada una base en su copia",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el fragmento vigente no cubre la misma secuencia",
            edit_truth_line(&truth, deleted_copy, |copy| {
                let index = extendable_deletion(copy).expect("deleción alargable");
                let deletion = &mut copy["segments"][0]["modifications"][index];
                deletion["end"] = serde_json::json!(deletion["end"].as_u64().expect("fin") + 1);
            }),
        ),
        (
            "fragmento insertado con otras bases",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el fragmento insertado no es la inserción de su modificación",
            edit_truth_line(&truth, inserted_copy, |copy| {
                for piece in copy["current_pieces"].as_array_mut().expect("fragmentos") {
                    if piece["kind"] == "inserted" {
                        let bases = piece["bases"].as_str().expect("bases").to_owned();
                        piece["bases"] = serde_json::json!(
                            bases.chars().map(another_base_char).collect::<String>()
                        );
                        break;
                    }
                }
            }),
        ),
        (
            "fragmento insertado de menos",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "fragmentos vigentes y sus modificaciones dan",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let pieces = copy["current_pieces"].as_array_mut().expect("fragmentos");
                let index = pieces
                    .iter()
                    .position(|piece| piece["kind"] == "inserted")
                    .expect("fragmento insertado");
                pieces.remove(index);
            }),
        ),
        (
            "modificación de una clase desconocida",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "F5 solo publica modificaciones SNP, inserción o deleción",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let index = modification_index(copy, "insertion");
                copy["segments"][0]["modifications"][index]["kind"] =
                    serde_json::json!("duplication");
            }),
        ),
        (
            "inserción en el punto cero",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "una inserción no se ancla en una base de su secuencia",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let index = modification_index(copy, "insertion");
                copy["segments"][0]["modifications"][index]["point"] = serde_json::json!(0);
            }),
        ),
        (
            "inserción con una base no canónica",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "una inserción no publica bases A/C/G/T",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let index = modification_index(copy, "insertion");
                copy["segments"][0]["modifications"][index]["bases"] = serde_json::json!("N");
            }),
        ),
        (
            "deleción vacía",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "una deleción no quita bases de su secuencia detrás de un ancla",
            edit_truth_line(&truth, deleted_copy, |copy| {
                let index = modification_index(copy, "deletion");
                let start = copy["segments"][0]["modifications"][index]["start"].clone();
                copy["segments"][0]["modifications"][index]["end"] = start;
            }),
        ),
        (
            "indel copiado al historial",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el historial no coincide con las modificaciones",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let index = modification_index(copy, "insertion");
                let event = copy["segments"][0]["modifications"][index].clone();
                copy["history"]
                    .as_array_mut()
                    .expect("historial")
                    .push(event);
            }),
        ),
        (
            "caso indel declarado SNP",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "case_kind no es la clase que ref/alt describen",
            edit_truth_line(&truth, insertion_genotype, |genotype| {
                genotype["case_kind"] = serde_json::json!("snp");
            }),
        ),
        (
            "locus de la deleción corrido",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el locus no es el que ref/alt fijan en la referencia",
            edit_truth_line(&truth, deletion_genotype, |genotype| {
                genotype["locus"]["end"] =
                    serde_json::json!(genotype["locus"]["end"].as_u64().expect("fin") + 1);
            }),
        ),
        (
            "alelo de inserción con otras bases",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el alelo tipado no es el ALT del locus",
            edit_truth_line(&truth, insertion_genotype, |genotype| {
                let bases = genotype["alleles"][1]["bases"]
                    .as_str()
                    .expect("bases")
                    .to_owned();
                genotype["alleles"][1]["bases"] =
                    serde_json::json!(bases.chars().map(another_base_char).collect::<String>());
            }),
        ),
        (
            "alelo de deleción con otro intervalo",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el alelo tipado no es el ALT del locus",
            edit_truth_line(&truth, deletion_genotype, |genotype| {
                let start = genotype["alleles"][1]["start"].as_u64().expect("inicio");
                let end = genotype["alleles"][1]["end"].as_u64().expect("fin");
                genotype["alleles"][1]["start"] = serde_json::json!(start + 7);
                genotype["alleles"][1]["end"] = serde_json::json!(end + 9);
            }),
        ),
        (
            "alelo de inserción con otro evento",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el alelo tipado no es el ALT del locus",
            edit_truth_line(&truth, insertion_genotype, |genotype| {
                genotype["alleles"][1]["event_id"] = serde_json::json!("SITE_OTRO");
            }),
        ),
        (
            "deleción que llega al final de la secuencia",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "una deleción no quita bases de su secuencia detrás de un ancla",
            edit_truth_line(&truth, deleted_copy, |copy| {
                let length = copy["segments"][0]["source"]["sequence_length"].clone();
                let index = extendable_deletion(copy).expect("deleción");
                copy["segments"][0]["modifications"][index]["end"] = length;
            }),
        ),
        (
            "inserción detrás de la última base",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "una inserción no se ancla en una base de su secuencia",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let length = copy["segments"][0]["source"]["sequence_length"].clone();
                let index = modification_index(copy, "insertion");
                copy["segments"][0]["modifications"][index]["point"] = length;
            }),
        ),
        (
            "alelo de deleción con otro evento",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el alelo tipado no es el ALT del locus",
            edit_truth_line(&truth, deletion_genotype, |genotype| {
                genotype["alleles"][1]["event_id"] = serde_json::json!("SITE_OTRO");
            }),
        ),
        (
            "f5_locus con los dos lados largos",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "ref/alt no son un SNP ni un indel anclado",
            edit_truth_line(&truth, deletion_genotype, |genotype| {
                let reference = genotype["f5_locus"]["ref"]
                    .as_str()
                    .expect("REF")
                    .to_owned();
                genotype["f5_locus"]["alt"] = serde_json::json!(format!("{reference}A"));
            }),
        ),
        (
            "f5_locus con una base no canónica",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "alt no es un alelo anclado canónico",
            edit_truth_line(&truth, insertion_genotype, |genotype| {
                let alternate = genotype["f5_locus"]["alt"]
                    .as_str()
                    .expect("ALT")
                    .to_owned();
                genotype["f5_locus"]["alt"] = serde_json::json!(format!("{alternate}N"));
            }),
        ),
        (
            "modificación sin clase",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "modificación sin kind",
            edit_truth_line(&truth, inserted_copy, |copy| {
                let index = modification_index(copy, "insertion");
                copy["segments"][0]["modifications"][index]
                    .as_object_mut()
                    .expect("modificación")
                    .remove("kind");
            }),
        ),
        (
            "fragmento insertado de otra fila haplotípica",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el fragmento insertado no repite la procedencia de su modificación",
            edit_truth_line(&truth, inserted_copy, |copy| {
                for piece in copy["current_pieces"].as_array_mut().expect("fragmentos") {
                    if piece["kind"] == "inserted" {
                        piece["provenance"]["matrix"]["matrix_source_id"] =
                            serde_json::json!("HAP_OTRO");
                        break;
                    }
                }
            }),
        ),
        (
            "inserción que repite su alelo",
            SITES_PATH,
            F5OracleCause::Site,
            "un sitio bialélico repite su alelo",
            set_cell(&sites, insertion, 6, &cell(&sites, insertion, 5)),
        ),
        (
            "case_id de un caso indel",
            TRUTH_PATH,
            F5OracleCause::Truth,
            "el case_id publicado no es el que DTC-061 deriva de su caso",
            edit_truth_line(&truth, insertion_genotype, |genotype| {
                genotype["case_id"] = serde_json::json!("CASE_otro");
            }),
        ),
    ];
    for (name, path, cause, reason, corrupted) in byte_cases {
        let mut staged = Staged::new(&published, "indel-corpus-byte");
        assert_ne!(
            corrupted,
            staged.text(path),
            "«{name}» no cambió ningún byte"
        );
        staged.rewrite(path, &corrupted);
        let (observed, detail) = audit_with_detail(&staged)
            .err()
            .unwrap_or_else(|| panic!("«{name}» pasó inadvertida"));
        assert_eq!(observed, cause, "«{name}» murió por {observed:?}: {detail}");
        assert!(
            detail.contains(reason),
            "«{name}» murió por otro motivo: {detail}"
        );
    }

    let other_reference = TempDir::new("indel-corpus-reference");
    let foreign = other_reference.path().join("other.fa");
    fs::write(&foreign, ">chr1\nACGT\n").expect("otra referencia");
    type DeclarationEdit = Box<dyn Fn(&mut F5PackageDeclaration)>;
    let declaration_cases: Vec<(&str, F5OracleCause, &str, DeclarationEdit)> = vec![
        (
            "recuento de SNP por no caber cambiado",
            F5OracleCause::Site,
            "los sitios rederivados dan",
            Box::new(|declaration| {
                declaration
                    .indel_sites
                    .as_mut()
                    .expect("indels")
                    .snp_fallbacks += 1;
            }),
        ),
        (
            "otra fracción de sitios indel",
            F5OracleCause::Site,
            "su clase, forma y longitud normativas dan",
            Box::new(|declaration| {
                declaration
                    .indel_sites
                    .as_mut()
                    .expect("indels")
                    .site_fraction = 0.0;
            }),
        ),
        (
            "parámetros fuera de dominio",
            F5OracleCause::Site,
            "salen de su dominio",
            Box::new(|declaration| {
                declaration.indel_sites.as_mut().expect("indels").max_length = 50;
            }),
        ),
        (
            "otra referencia",
            F5OracleCause::Link,
            "la referencia releída mide",
            Box::new(move |declaration| {
                declaration
                    .indel_sites
                    .as_mut()
                    .expect("indels")
                    .reference_path = foreign.clone();
            }),
        ),
        (
            // Un directorio se abre, pero su lectura falla a mitad: es el
            // fallo de E/S de la relectura, alcanzable (revisión de la
            // entrega 5).
            "referencia que es un directorio",
            F5OracleCause::ArtifactMissing,
            "Is a directory",
            Box::new(|declaration| {
                declaration
                    .indel_sites
                    .as_mut()
                    .expect("indels")
                    .reference_path = std::env::temp_dir();
            }),
        ),
        (
            "referencia ausente",
            F5OracleCause::ArtifactMissing,
            "",
            Box::new(|declaration| {
                declaration
                    .indel_sites
                    .as_mut()
                    .expect("indels")
                    .reference_path = PathBuf::from("/no/existe/ref.fa");
            }),
        ),
    ];
    for (name, cause, reason, edit) in declaration_cases {
        let mut staged = Staged::new(&published, "indel-corpus-declaration");
        edit(&mut staged.declaration);
        let (observed, detail) = audit_with_detail(&staged)
            .err()
            .unwrap_or_else(|| panic!("«{name}» pasó inadvertida"));
        assert_eq!(observed, cause, "«{name}» murió por {observed:?}: {detail}");
        assert!(
            detail.contains(reason),
            "«{name}» murió por otro motivo: {detail}"
        );
    }
}

/// Un bloque desplazado más allá del final de su secuencia, con sus sitios,
/// pasa todas las comprobaciones de los TSV —el `BLK_` y el `SITE_` no
/// dependen de las coordenadas— y solo la relectura de la referencia puede
/// notar que pide bases que no existen. La huella es la buena: lo que falla
/// es la coordenada, no el fichero.
#[test]
fn a_site_beyond_its_reference_is_refused_by_the_reference_reader() {
    let published = publish("indel-beyond", &indel_fixture());
    let mut staged = Staged::new(&published, "indel-beyond-stage");
    let layout = staged.text(LAYOUT_PATH);
    let last = layout.lines().count() - 2;
    let block_id = cell(&layout, last, 0);
    let shift = 1_000_000_u64;
    let moved = |text: &str, row: usize, column: usize| {
        (cell(text, row, column).parse::<u64>().expect("coordenada") + shift).to_string()
    };
    let layout = set_cell(&layout, last, 2, &moved(&layout, last, 2));
    let layout = set_cell(&layout, last, 3, &moved(&layout, last, 3));
    let mut sites = staged.text(SITES_PATH);
    for row in 0..sites.lines().count() - 1 {
        if cell(&sites, row, 0) == block_id {
            sites = set_cell(&sites, row, 4, &moved(&sites, row, 4));
        }
    }
    staged.rewrite(LAYOUT_PATH, &layout);
    staged.rewrite(SITES_PATH, &sites);
    let (cause, detail) = audit_with_detail(&staged).expect_err("bases que no existen");
    assert_eq!(cause, F5OracleCause::Site, "{detail}");
    assert!(
        detail.contains("un sitio pide una base que la referencia no tiene"),
        "{detail}"
    );
}

/// Sin `indel_sites` en la declaración, un `ref` de dos bases no es un alelo
/// anclado admisible: el lector de siempre exige una base, como antes de esta
/// ampliación.
#[test]
fn without_indel_sites_a_multi_base_allele_is_still_refused() {
    let published = publish("indel-off", &Fixture::default());
    let mut staged = Staged::new(&published, "indel-off-stage");
    let sites = staged.text(SITES_PATH);
    let corrupted = set_cell(&sites, 0, 5, &format!("{}A", cell(&sites, 0, 5)));
    staged.rewrite(SITES_PATH, &corrupted);
    let (cause, detail) = audit_with_detail(&staged).expect_err("dos bases sin indels");
    assert_eq!(cause, F5OracleCause::Site);
    assert!(detail.contains("no es una base canónica"), "{detail}");
}
