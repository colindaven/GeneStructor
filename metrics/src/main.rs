use std::collections::{BTreeMap, HashMap, HashSet};
use std::env;
use std::error::Error;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

type Result<T> = std::result::Result<T, Box<dyn Error>>;
type Interval = (i64, i64);
type DomainIntervals = (Vec<Interval>, Vec<Interval>);

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|arg| arg == "--help" || arg == "-h") {
        print_help();
        return Ok(());
    }
    let options = parse_options(&args[1..])?;
    match args[0].as_str() {
        "structure" => structure_command(&options),
        "table" => table_command(&options),
        "simplify-gff" => simplify_gff_command(&options),
        "transcript-ids" => transcript_ids_command(&options),
        "rename-chr" => rename_chr_command(&options),
        "plot-gene" => plot_gene_command(&options),
        "scan-structures" => scan_structures_command(&options),
        "foldseek-batch" => foldseek_batch_command(&options),
        command => Err(format!("unknown command {command:?}; use --help").into()),
    }
}

fn print_help() {
    println!(
        "GeneStructor metrics (no R runtime or third-party crates required)\n\
         \n\
         Usage:\n\
           genestructor-metrics structure --input-dir DIR --out FILE\n\
           genestructor-metrics table --ids FILE --out FILE [--structure-map FILE]\n\
             [--structures FILE] [--foldseek-pdb FILE] [--foldseek-afsp FILE]\n\
             [--foldseek-csv FILE] [--exclude-taxon NAME] [--interpro FILE]\n\
             [--psauron FILE]\n\
           genestructor-metrics simplify-gff --input FILE --out FILE\n\
           genestructor-metrics transcript-ids --input FILE --out FILE\n\
           genestructor-metrics rename-chr --input FILE --out FILE\n\
           genestructor-metrics plot-gene --ranked FILE --gff FILE --gene ID [--out FILE.svg]\n\
           genestructor-metrics scan-structures --input-dir DIR --out FILE.csv [--max-workers N] [--limit N]\n\
           genestructor-metrics foldseek-batch --pdb-dir DIR --afsp-dir DIR --out FILE.csv [--exclude-taxon NAME]\n\
         \n\
         `structure` reads .pdb and .cif files and emits per-residue pLDDT counts.\n\
         `table` combines the same evidence inputs as scripts/build_metrics_table.R.\n\
         `simplify-gff` retains selected GFF3 attributes; `transcript-ids` writes\n\
         ID/Parent pairs for mRNA features; `rename-chr` prefixes numeric 1-12.\n\
         `plot-gene` renders ranked gene models to SVG; `scan-structures` recursively\n\
         processes JSON/PDB/mmCIF files and emits pTM/pLDDT plus file metadata;\n\
         `foldseek-batch` merges per-query Foldseek m8 directories."
    );
}

fn parse_options(args: &[String]) -> Result<HashMap<String, String>> {
    let mut options = HashMap::new();
    let mut index = 0;
    while index < args.len() {
        let name = args[index]
            .strip_prefix("--")
            .ok_or_else(|| format!("expected an option, got {:?}", args[index]))?;
        if index + 1 == args.len() || args[index + 1].starts_with("--") {
            return Err(format!("missing value for --{name}").into());
        }
        if options
            .insert(name.to_owned(), args[index + 1].clone())
            .is_some()
        {
            return Err(format!("option --{name} was supplied more than once").into());
        }
        index += 2;
    }
    Ok(options)
}

fn required<'a>(options: &'a HashMap<String, String>, name: &str) -> Result<&'a str> {
    options
        .get(name)
        .map(String::as_str)
        .ok_or_else(|| format!("--{name} is required").into())
}

fn read_delimited(path: &str, delimiter: char) -> Result<Vec<Vec<String>>> {
    let file = File::open(path)?;
    let mut rows = Vec::new();
    for (line_number, line) in BufReader::new(file).lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        rows.push(
            split_delimited(&line, delimiter)
                .map_err(|message| format!("{path}:{}: {message}", line_number + 1))?,
        );
    }
    Ok(rows)
}

fn split_delimited(line: &str, delimiter: char) -> std::result::Result<Vec<String>, String> {
    let mut fields = Vec::new();
    let mut field = String::new();
    let mut chars = line.chars().peekable();
    let mut quoted = false;
    while let Some(ch) = chars.next() {
        match ch {
            '"' if quoted && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' => quoted = !quoted,
            ch if ch == delimiter && !quoted => {
                fields.push(std::mem::take(&mut field));
            }
            _ => field.push(ch),
        }
    }
    if quoted {
        return Err("unterminated quoted field".to_owned());
    }
    fields.push(field);
    Ok(fields)
}

fn write_delimited(
    path: &str,
    delimiter: char,
    headers: &[&str],
    rows: &[Vec<String>],
) -> Result<()> {
    let mut file = File::create(path)?;
    writeln!(file, "{}", headers.join(&delimiter.to_string()))?;
    for row in rows {
        let values = row
            .iter()
            .map(|value| {
                if value.contains(delimiter) || value.contains(['\n', '\r', '"']) {
                    format!("\"{}\"", value.replace('"', "\"\""))
                } else {
                    value.clone()
                }
            })
            .collect::<Vec<_>>();
        writeln!(file, "{}", values.join(&delimiter.to_string()))?;
    }
    Ok(())
}

fn gff_input_output(options: &HashMap<String, String>) -> Result<(&str, &str)> {
    Ok((required(options, "input")?, required(options, "out")?))
}

fn simplify_gff_command(options: &HashMap<String, String>) -> Result<()> {
    let (input, output) = gff_input_output(options)?;
    let mut writer = File::create(output)?;
    let mut processed = 0usize;
    for (line_number, line) in BufReader::new(File::open(input)?).lines().enumerate() {
        let line = line?;
        if line.starts_with('#') {
            writeln!(writer, "{line}")?;
            continue;
        }
        if let Some(simplified) = simplify_gff_line(&line) {
            writeln!(writer, "{simplified}")?;
        } else {
            eprintln!(
                "warning: {input}:{} has fewer than 9 tab-separated fields; copied unchanged",
                line_number + 1
            );
            writeln!(writer, "{line}")?;
        }
        processed += 1;
    }
    println!("Simplified {processed} GFF records to {output}");
    Ok(())
}

fn transcript_ids_command(options: &HashMap<String, String>) -> Result<()> {
    let (input, output) = gff_input_output(options)?;
    let mut writer = File::create(output)?;
    writeln!(writer, "ID\tParent")?;
    let mut seen = HashSet::new();
    let mut count = 0usize;
    for (line_number, line) in BufReader::new(File::open(input)?).lines().enumerate() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields = line.split('\t').collect::<Vec<_>>();
        if fields.len() < 9 || fields[2] != "mRNA" {
            continue;
        }
        let attributes = parse_gff_attributes(fields[8]);
        let id = attributes.get("ID").map(String::as_str).unwrap_or("NA");
        let parent = attributes.get("Parent").map(String::as_str).unwrap_or("NA");
        let pair = (id.to_owned(), parent.to_owned());
        if seen.insert(pair.clone()) {
            writeln!(writer, "{}\t{}", pair.0, pair.1)?;
            count += 1;
        }
        if (id == "NA" || parent == "NA") && !fields[8].is_empty() {
            eprintln!(
                "warning: {input}:{} mRNA feature is missing {}",
                line_number + 1,
                if id == "NA" && parent == "NA" {
                    "ID and Parent"
                } else if id == "NA" {
                    "ID"
                } else {
                    "Parent"
                }
            );
        }
    }
    println!("Wrote {count} distinct mRNA ID/Parent pairs to {output}");
    Ok(())
}

fn parse_gff_attributes(attributes: &str) -> HashMap<String, String> {
    let mut parsed = HashMap::new();
    for (key, value) in attributes.split(';').filter_map(|attribute| {
        let (key, value) = attribute.split_once('=')?;
        Some((key, value))
    }) {
        parsed
            .entry(key.to_owned())
            .or_insert_with(|| value.to_owned());
    }
    parsed
}

fn simplify_gff_line(line: &str) -> Option<String> {
    let mut fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
    if fields.len() < 9 {
        return None;
    }
    fields[8] = fields[8]
        .split(';')
        .filter(|attribute| {
            ["ID=", "Parent=", "protein_id=", "Name=", "transcript_id="]
                .iter()
                .any(|prefix| attribute.starts_with(prefix))
        })
        .collect::<Vec<_>>()
        .join(";");
    Some(fields.join("\t"))
}

fn renamed_seqid(seqid: &str) -> Option<String> {
    let number = seqid.parse::<u8>().ok()?;
    (1..=12)
        .contains(&number)
        .then(|| format!("chr{number:02}"))
}

fn rename_chr_command(options: &HashMap<String, String>) -> Result<()> {
    let (input, output) = gff_input_output(options)?;
    let mut writer = File::create(output)?;
    let mut renamed = 0usize;
    for line in BufReader::new(File::open(input)?).lines() {
        let line = line?;
        if line.starts_with('#') {
            writeln!(writer, "{line}")?;
            continue;
        }
        let (seqid, rest) = line.split_once('\t').unwrap_or((&line, ""));
        if let Some(new_seqid) = renamed_seqid(seqid) {
            if line.contains('\t') {
                writeln!(writer, "{new_seqid}\t{rest}")?;
            } else {
                writeln!(writer, "{new_seqid}")?;
            }
            renamed += 1;
            continue;
        }
        writeln!(writer, "{line}")?;
    }
    println!("Renamed {renamed} chromosome fields in {output}");
    Ok(())
}

#[derive(Clone)]
struct PlotFeature {
    start: i64,
    end: i64,
    kind: String,
}

struct PlotTranscript {
    id: String,
    rank: u32,
    score: String,
    source: String,
    strand: String,
    features: Vec<PlotFeature>,
}

fn plot_gene_command(options: &HashMap<String, String>) -> Result<()> {
    let ranked_path = required(options, "ranked")?;
    let gff_path = required(options, "gff")?;
    let gene = required(options, "gene")?;
    let default_output = format!("{}.svg", sanitize_filename(gene));
    let output = options
        .get("out")
        .map(String::as_str)
        .unwrap_or(&default_output);
    if !output.to_ascii_lowercase().ends_with(".svg") {
        return Err("plot-gene currently writes SVG; --out must end in .svg".into());
    }
    let width_inches = options
        .get("width")
        .map(|value| value.parse::<f64>())
        .transpose()?
        .unwrap_or(10.0);
    if !width_inches.is_finite() || width_inches < 7.0 {
        return Err("--width must be a finite number of at least 7 inches".into());
    }

    let ranked_rows = read_delimited(ranked_path, '\t')?;
    let ranked_header = ranked_rows.first().ok_or("ranked table is empty")?;
    let gene_col = header_index(ranked_header, "Gene")?;
    let rank_col = header_index(ranked_header, "ML_rank")?;
    let collapsed_col = header_index(ranked_header, "transcript_id_collapsed")?;
    let score_col = header_index(ranked_header, "median_pred_CT")?;
    let mut transcripts = Vec::new();
    let mut seen = HashSet::new();
    for (line_number, row) in ranked_rows.iter().enumerate().skip(1) {
        if row.len() <= gene_col.max(rank_col).max(collapsed_col).max(score_col)
            || row[gene_col] != gene
        {
            continue;
        }
        let rank = row[rank_col].parse::<u32>().map_err(|error| {
            format!(
                "{ranked_path}:{}: invalid ML_rank: {error}",
                line_number + 1
            )
        })?;
        for id in row[collapsed_col]
            .split([';', ','])
            .map(str::trim)
            .filter(|id| !id.is_empty() && *id != "NA")
        {
            if seen.insert(id.to_owned()) {
                transcripts.push(PlotTranscript {
                    id: id.to_owned(),
                    rank,
                    score: row[score_col].clone(),
                    source: source_for_transcript(id),
                    strand: String::new(),
                    features: Vec::new(),
                });
            }
        }
    }
    if transcripts.is_empty() {
        return Err(format!("gene {gene:?} not found in {ranked_path}").into());
    }

    let transcript_lookup = transcripts
        .iter()
        .enumerate()
        .map(|(index, transcript)| (transcript.id.clone(), index))
        .collect::<HashMap<_, _>>();
    for line in BufReader::new(File::open(gff_path)?).lines() {
        let line = line?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields = line.split('\t').collect::<Vec<_>>();
        if fields.len() < 9 || !matches!(fields[2], "CDS" | "five_prime_UTR" | "three_prime_UTR") {
            continue;
        }
        let Ok(start) = fields[3].parse::<i64>() else {
            continue;
        };
        let Ok(end) = fields[4].parse::<i64>() else {
            continue;
        };
        let attributes = parse_gff_attributes(fields[8]);
        let Some(parent) = attributes.get("Parent") else {
            continue;
        };
        if let Some(&transcript_index) = transcript_lookup.get(parent) {
            let transcript = &mut transcripts[transcript_index];
            transcript.strand = fields[6].to_owned();
            transcript.features.push(PlotFeature {
                start: start.min(end),
                end: start.max(end),
                kind: fields[2].to_owned(),
            });
        }
    }
    transcripts.retain(|transcript| !transcript.features.is_empty());
    if transcripts.is_empty() {
        return Err(format!("no CDS or UTR features found for gene {gene:?} in {gff_path}").into());
    }
    transcripts.sort_by(|left, right| {
        let left_length = transcript_bounds(left).1 - transcript_bounds(left).0;
        let right_length = transcript_bounds(right).1 - transcript_bounds(right).0;
        left.rank
            .cmp(&right.rank)
            .then_with(|| right_length.cmp(&left_length))
            .then_with(|| left.id.cmp(&right.id))
    });

    let width = width_inches * 96.0;
    write_gene_svg(output, gene, width, &transcripts)?;
    println!("Wrote gene model plot to {output}");
    Ok(())
}

fn transcript_bounds(transcript: &PlotTranscript) -> (i64, i64) {
    (
        transcript
            .features
            .iter()
            .map(|feature| feature.start)
            .min()
            .unwrap_or(0),
        transcript
            .features
            .iter()
            .map(|feature| feature.end)
            .max()
            .unwrap_or(0),
    )
}

fn source_for_transcript(id: &str) -> String {
    if id.starts_with("OsNip") {
        "Gramene".to_owned()
    } else if id.starts_with("LOC") {
        "RGAP".to_owned()
    } else if id.starts_with("Os") {
        "RAPDB".to_owned()
    } else {
        "Other".to_owned()
    }
}

fn write_gene_svg(
    output: &str,
    gene: &str,
    width: f64,
    transcripts: &[PlotTranscript],
) -> Result<()> {
    let height = (150.0 + transcripts.len() as f64 * 64.0).max(400.0);
    let left = 250.0;
    let right = width - 250.0;
    let x_min = transcripts
        .iter()
        .map(|transcript| transcript_bounds(transcript).0)
        .min()
        .unwrap_or(0);
    let x_max = transcripts
        .iter()
        .map(|transcript| transcript_bounds(transcript).1)
        .max()
        .unwrap_or(1);
    let span = (x_max - x_min).max(1) as f64;
    let scale_x = |position: i64| left + (position - x_min) as f64 / span * (right - left);
    let colors = [
        ("RAPDB", "#E69F00"),
        ("RGAP", "#56B4E9"),
        ("Gramene", "#009E73"),
        ("Other", "#999999"),
    ];
    let mut svg = File::create(output)?;
    writeln!(
        svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}px\" height=\"{height:.0}px\" viewBox=\"0 0 {width:.0} {height:.0}\">"
    )?;
    writeln!(svg, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")?;
    writeln!(
        svg,
        "<text x=\"{:.1}\" y=\"34\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"20\" font-weight=\"bold\">Gene models for {}</text>",
        width / 2.0,
        xml_escape(gene)
    )?;

    let axis_y = height - 60.0;
    writeln!(svg, "<line x1=\"{left:.1}\" y1=\"{axis_y:.1}\" x2=\"{right:.1}\" y2=\"{axis_y:.1}\" stroke=\"#444\"/>")?;
    for tick in 0..=4 {
        let x = left + (right - left) * tick as f64 / 4.0;
        let coordinate = x_min as f64 + span * tick as f64 / 4.0;
        writeln!(
            svg,
            "<line x1=\"{x:.1}\" y1=\"{axis_y:.1}\" x2=\"{x:.1}\" y2=\"{:.1}\" stroke=\"#444\"/>",
            axis_y + 5.0
        )?;
        writeln!(
            svg,
            "<text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#333\">{:.2} Mb</text>",
            axis_y + 21.0,
            coordinate / 1_000_000.0
        )?;
    }
    writeln!(
        svg,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\">Genomic coordinates</text>",
        width / 2.0,
        height - 12.0
    )?;

    for (index, transcript) in transcripts.iter().enumerate() {
        let y = 90.0 + index as f64 * 64.0;
        let (start, end) = transcript_bounds(transcript);
        let x_start = scale_x(start);
        let x_end = scale_x(end);
        let color = colors
            .iter()
            .find(|(source, _)| *source == transcript.source)
            .map(|(_, color)| *color)
            .unwrap_or("#999999");
        writeln!(svg, "<line x1=\"{x_start:.2}\" y1=\"{y:.2}\" x2=\"{x_end:.2}\" y2=\"{y:.2}\" stroke=\"#222\" stroke-width=\"2\"/>")?;
        for feature in &transcript.features {
            let x1 = scale_x(feature.start);
            let x2 = scale_x(feature.end);
            let feature_height = if feature.kind == "CDS" { 18.0 } else { 10.0 };
            writeln!(
                svg,
                "<rect x=\"{x1:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{feature_height:.1}\" fill=\"{color}\" stroke=\"white\" stroke-width=\"0.5\"/>",
                y - feature_height / 2.0,
                (x2 - x1).max(1.0)
            )?;
        }
        let direction = if transcript.strand == "-" { -1.0 } else { 1.0 };
        let (tip_x, base_x) = if direction > 0.0 {
            (x_end + 14.0, x_end)
        } else {
            (x_start - 14.0, x_start)
        };
        writeln!(
            svg,
            "<path d=\"M {base_x:.2} {y:.2} L {tip_x:.2} {:.2} L {base_x:.2} {:.2} Z\" fill=\"#222\"/>",
            y - 6.0,
            y + 6.0
        )?;
        let (label_x, anchor) = if transcript.strand == "-" {
            (x_end + 22.0, "start")
        } else {
            (x_start - 22.0, "end")
        };
        writeln!(
            svg,
            "<text x=\"{label_x:.2}\" y=\"{:.2}\" text-anchor=\"{anchor}\" font-family=\"sans-serif\" font-size=\"12\" font-weight=\"bold\" fill=\"{color}\">{}</text>",
            y - 2.0,
            xml_escape(&transcript.id)
        )?;
        writeln!(
            svg,
            "<text x=\"{label_x:.2}\" y=\"{:.2}\" text-anchor=\"{anchor}\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#333\">Rank {}, p={}</text>",
            y + 14.0,
            transcript.rank,
            xml_escape(&transcript.score)
        )?;
    }

    let legend_y = 54.0;
    let mut legend_x = (width - 360.0) / 2.0;
    for (source, color) in colors {
        writeln!(svg, "<rect x=\"{legend_x:.1}\" y=\"{legend_y:.1}\" width=\"12\" height=\"12\" fill=\"{color}\"/>")?;
        writeln!(
            svg,
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"11\">{source}</text>",
            legend_x + 17.0,
            legend_y + 11.0
        )?;
        legend_x += 90.0;
    }
    writeln!(svg, "</svg>")?;
    Ok(())
}

#[derive(Default)]
struct StructureFileMetrics {
    idx: String,
    file_name: String,
    file_path: String,
    file_type: String,
    source: String,
    ptm: Option<f64>,
    mean_plddt: Option<f64>,
    total_residues: Option<usize>,
    plddt_counts: [Option<usize>; 5],
    error: Option<String>,
}

fn scan_structures_command(options: &HashMap<String, String>) -> Result<()> {
    let input_dir = required(options, "input-dir")?;
    let output = required(options, "out")?;
    let root = Path::new(input_dir);
    if !root.is_dir() {
        return Err(format!("input directory does not exist: {input_dir}").into());
    }
    let limit = options
        .get("limit")
        .map(|value| value.parse::<usize>())
        .transpose()?;
    let workers = options
        .get("max-workers")
        .map(|value| value.parse::<usize>())
        .transpose()?
        .unwrap_or(4)
        .clamp(1, 4);
    let mut paths = Vec::new();
    collect_structure_paths(root, &mut paths)?;
    paths.sort();
    if let Some(limit) = limit.filter(|limit| *limit > 0) {
        paths.truncate(limit);
    }
    if paths.is_empty() {
        write_delimited(output, ',', &[], &[])?;
        println!("No .json/.pdb/.cif files found. Wrote empty output to {output}");
        return Ok(());
    }
    let next = AtomicUsize::new(0);
    let results = Mutex::new(Vec::with_capacity(paths.len()));
    thread::scope(|scope| {
        for _ in 0..workers.min(paths.len()) {
            let paths = &paths;
            let next = &next;
            let results = &results;
            scope.spawn(move || loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                let Some(path) = paths.get(index) else {
                    break;
                };
                let metrics = parse_structure_file(path);
                results
                    .lock()
                    .expect("metrics result mutex poisoned")
                    .push((index, metrics));
            });
        }
    });
    let mut results = results
        .into_inner()
        .map_err(|_| "metrics result mutex poisoned")?;
    results.sort_by_key(|(index, _)| *index);
    let metrics = results
        .into_iter()
        .map(|(_, metrics)| metrics)
        .collect::<Vec<_>>();
    for metric in &metrics {
        if let Some(error) = &metric.error {
            eprintln!("warning: {}: {error}", metric.file_path);
        }
    }
    let rows = metrics
        .iter()
        .map(StructureFileMetrics::to_row)
        .collect::<Vec<_>>();
    write_delimited(
        output,
        ',',
        &[
            "idx",
            "file_name",
            "file_path",
            "file_type",
            "source",
            "ptm",
            "mean_plddt",
            "total_residues",
            "plddt_50",
            "plddt_60",
            "plddt_70",
            "plddt_80",
            "plddt_90",
            "error",
        ],
        &rows,
    )?;
    println!("Processed {} structure files to {output}", metrics.len());
    Ok(())
}

impl StructureFileMetrics {
    fn to_row(&self) -> Vec<String> {
        let mut row = vec![
            self.idx.clone(),
            self.file_name.clone(),
            self.file_path.clone(),
            self.file_type.clone(),
            self.source.clone(),
            fmt_option(self.ptm),
            fmt_option(self.mean_plddt),
            self.total_residues
                .map(|value| value.to_string())
                .unwrap_or_else(|| "NA".into()),
        ];
        row.extend(self.plddt_counts.iter().map(|value| {
            value
                .map(|count| count.to_string())
                .unwrap_or_else(|| "NA".into())
        }));
        row.push(self.error.clone().unwrap_or_else(|| "NA".into()));
        row
    }
}

fn collect_structure_paths(directory: &Path, paths: &mut Vec<PathBuf>) -> Result<()> {
    for entry in fs::read_dir(directory)? {
        let entry = entry?;
        let file_type = entry.file_type()?;
        let path = entry.path();
        if file_type.is_dir() {
            collect_structure_paths(&path, paths)?;
        } else if file_type.is_file()
            && matches!(
                path.extension()
                    .and_then(|extension| extension.to_str())
                    .map(str::to_ascii_lowercase)
                    .as_deref(),
                Some("json" | "pdb" | "cif")
            )
        {
            paths.push(path);
        }
    }
    Ok(())
}

fn parse_structure_file(path: &Path) -> StructureFileMetrics {
    let file_name = path
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or_default();
    let extension = path
        .extension()
        .and_then(|extension| extension.to_str())
        .unwrap_or_default();
    let mut result = StructureFileMetrics {
        idx: path
            .file_stem()
            .and_then(|name| name.to_str())
            .unwrap_or_default()
            .to_owned(),
        file_name: file_name.to_owned(),
        file_path: path.to_string_lossy().into_owned(),
        file_type: extension.to_ascii_lowercase(),
        source: "other".to_owned(),
        ..StructureFileMetrics::default()
    };
    let content = match fs::read_to_string(path) {
        Ok(content) => content,
        Err(error) => {
            result.error = Some(error.to_string());
            return result;
        }
    };
    result.source = detect_source(path, &content);
    result.ptm = extract_ptm(&content);
    match extension.to_ascii_lowercase().as_str() {
        "json" => match parse_json_structure(&content) {
            Ok((ptm, scores)) => {
                result.ptm = ptm.or(result.ptm);
                set_plddt_summary(&mut result, scores);
            }
            Err(error) => result.error = Some(error),
        },
        "pdb" => {
            let residues = parse_pdb_text(&content);
            let scores = residue_mean_scores(&residues);
            if scores.is_empty() {
                result.error = Some("No valid B-factors extracted from PDB file".into());
            }
            set_plddt_summary(&mut result, scores);
        }
        "cif" => match parse_cif_text(&content) {
            Ok(residues) => {
                let scores = residue_mean_scores(&residues);
                if scores.is_empty() {
                    result.error = Some("No valid B-factors extracted from CIF file".into());
                }
                set_plddt_summary(&mut result, scores);
            }
            Err(error) => result.error = Some(error),
        },
        _ => result.error = Some(format!("Unsupported extension: .{extension}")),
    }
    result
}

fn parse_pdb_text(text: &str) -> BTreeMap<String, Vec<f64>> {
    let mut residues = BTreeMap::new();
    for line in text.lines() {
        if !(line.starts_with("ATOM") || line.starts_with("HETATM")) || line.len() < 66 {
            continue;
        }
        let chain = line.get(21..22).unwrap_or("").trim();
        let sequence = line.get(22..26).unwrap_or("").trim();
        let insertion = line.get(26..27).unwrap_or("").trim();
        if let Ok(value) = line[60..66].trim().parse::<f64>() {
            residues
                .entry(format!("{chain}:{sequence}:{insertion}"))
                .or_insert_with(Vec::new)
                .push(value);
        }
    }
    residues
}

fn parse_json_structure(text: &str) -> std::result::Result<(Option<f64>, Vec<f64>), String> {
    let mut parser = SimpleJsonParser::new(text);
    let value = parser.parse_value()?;
    let ptm = json_find(&value, "ptm").and_then(json_number);
    let plddt = json_find(&value, "plddt")
        .map(|value| match value {
            JsonValue::Array(values) => values.iter().filter_map(json_number).collect(),
            value => json_number(value).into_iter().collect(),
        })
        .unwrap_or_default();
    Ok((ptm, plddt))
}

fn set_plddt_summary(result: &mut StructureFileMetrics, scores: Vec<f64>) {
    if scores.is_empty() {
        return;
    }
    result.mean_plddt = Some(scores.iter().sum::<f64>() / scores.len() as f64);
    result.total_residues = Some(scores.len());
    result.plddt_counts = [50.0, 60.0, 70.0, 80.0, 90.0]
        .map(|threshold| Some(scores.iter().filter(|score| **score > threshold).count()));
}

fn residue_mean_scores(residues: &BTreeMap<String, Vec<f64>>) -> Vec<f64> {
    residues
        .values()
        .filter(|values| !values.is_empty())
        .map(|values| values.iter().sum::<f64>() / values.len() as f64)
        .collect()
}

fn detect_source(path: &Path, text: &str) -> String {
    let sample = format!(
        "{}\n{}",
        path.to_string_lossy(),
        text.chars().take(5000).collect::<String>()
    )
    .to_ascii_lowercase();
    if sample.contains("colabfold") {
        "colabfold".into()
    } else if sample.contains("alphafold") || sample.contains("af2") {
        "alphafold2".into()
    } else {
        "other".into()
    }
}

fn extract_ptm(text: &str) -> Option<f64> {
    for line in text.lines() {
        let lowercase = line.to_ascii_lowercase();
        let Some(position) = lowercase.find("ptm") else {
            continue;
        };
        let suffix = &line[position + 3..];
        let Some(delimiter) = suffix.find([':', '=']) else {
            continue;
        };
        let number = suffix[delimiter + 1..]
            .trim_start()
            .chars()
            .take_while(|character| {
                character.is_ascii_digit() || matches!(character, '.' | '-' | '+')
            })
            .collect::<String>();
        if let Ok(value) = number.parse::<f64>() {
            return Some(value);
        }
    }
    None
}

fn json_find<'a>(value: &'a JsonValue, target: &str) -> Option<&'a JsonValue> {
    match value {
        JsonValue::Object(entries) => entries
            .iter()
            .find(|(key, _)| key == target)
            .map(|(_, value)| value)
            .or_else(|| {
                entries
                    .iter()
                    .find_map(|(_, value)| json_find(value, target))
            }),
        JsonValue::Array(values) => values.iter().find_map(|value| json_find(value, target)),
        _ => None,
    }
}

fn json_number(value: &JsonValue) -> Option<f64> {
    match value {
        JsonValue::Number(number) if number.is_finite() => Some(*number),
        JsonValue::String(number) => number
            .parse::<f64>()
            .ok()
            .filter(|number| number.is_finite()),
        _ => None,
    }
}

#[derive(Debug)]
enum JsonValue {
    Object(Vec<(String, JsonValue)>),
    Array(Vec<JsonValue>),
    String(String),
    Number(f64),
    Other,
}

struct SimpleJsonParser<'a> {
    input: &'a [u8],
    position: usize,
}

impl<'a> SimpleJsonParser<'a> {
    fn new(input: &'a str) -> Self {
        Self {
            input: input.as_bytes(),
            position: 0,
        }
    }

    fn parse_value(&mut self) -> std::result::Result<JsonValue, String> {
        self.skip_whitespace();
        match self.peek() {
            Some(b'{') => self.parse_object(),
            Some(b'[') => self.parse_array(),
            Some(b'"') => self.parse_string().map(JsonValue::String),
            Some(b'-' | b'0'..=b'9') => self.parse_number(),
            Some(_) => {
                while self.peek().is_some_and(|byte| {
                    !matches!(byte, b',' | b']' | b'}' | b' ' | b'\n' | b'\r' | b'\t')
                }) {
                    self.position += 1;
                }
                Ok(JsonValue::Other)
            }
            None => Err("unexpected end of JSON".into()),
        }
    }

    fn parse_object(&mut self) -> std::result::Result<JsonValue, String> {
        self.position += 1;
        let mut entries = Vec::new();
        loop {
            self.skip_whitespace();
            if self.peek() == Some(b'}') {
                self.position += 1;
                break;
            }
            let key = self.parse_string()?;
            self.skip_whitespace();
            if self.peek() != Some(b':') {
                return Err("expected ':' in JSON object".into());
            }
            self.position += 1;
            let value = self.parse_value()?;
            entries.push((key, value));
            self.skip_whitespace();
            match self.peek() {
                Some(b',') => self.position += 1,
                Some(b'}') => {
                    self.position += 1;
                    break;
                }
                _ => return Err("expected ',' or '}' in JSON object".into()),
            }
        }
        Ok(JsonValue::Object(entries))
    }

    fn parse_array(&mut self) -> std::result::Result<JsonValue, String> {
        self.position += 1;
        let mut values = Vec::new();
        loop {
            self.skip_whitespace();
            if self.peek() == Some(b']') {
                self.position += 1;
                break;
            }
            values.push(self.parse_value()?);
            self.skip_whitespace();
            match self.peek() {
                Some(b',') => self.position += 1,
                Some(b']') => {
                    self.position += 1;
                    break;
                }
                _ => return Err("expected ',' or ']' in JSON array".into()),
            }
        }
        Ok(JsonValue::Array(values))
    }

    fn parse_string(&mut self) -> std::result::Result<String, String> {
        if self.peek() != Some(b'"') {
            return Err("expected JSON string".into());
        }
        self.position += 1;
        let mut output = String::new();
        let mut segment_start = self.position;
        while let Some(byte) = self.peek() {
            match byte {
                b'"' => {
                    output.push_str(
                        std::str::from_utf8(&self.input[segment_start..self.position])
                            .map_err(|error| error.to_string())?,
                    );
                    self.position += 1;
                    return Ok(output);
                }
                b'\\' => {
                    output.push_str(
                        std::str::from_utf8(&self.input[segment_start..self.position])
                            .map_err(|error| error.to_string())?,
                    );
                    self.position += 1;
                    match self.peek() {
                        Some(b'"') => output.push('"'),
                        Some(b'\\') => output.push('\\'),
                        Some(b'/') => output.push('/'),
                        Some(b'b') => output.push('\u{0008}'),
                        Some(b'f') => output.push('\u{000c}'),
                        Some(b'n') => output.push('\n'),
                        Some(b'r') => output.push('\r'),
                        Some(b't') => output.push('\t'),
                        Some(b'u') => {
                            self.position += 1;
                            let first = self.parse_hex4()?;
                            let codepoint = if (0xD800..=0xDBFF).contains(&first) {
                                if self.input.get(self.position..self.position + 2) != Some(b"\\u")
                                {
                                    return Err("invalid JSON surrogate pair".into());
                                }
                                self.position += 2;
                                let second = self.parse_hex4()?;
                                if !(0xDC00..=0xDFFF).contains(&second) {
                                    return Err("invalid JSON surrogate pair".into());
                                }
                                0x10000
                                    + (((first as u32 - 0xD800) << 10) | (second as u32 - 0xDC00))
                            } else if (0xDC00..=0xDFFF).contains(&first) {
                                return Err("unexpected low surrogate in JSON string".into());
                            } else {
                                first as u32
                            };
                            output.push(
                                char::from_u32(codepoint).ok_or("invalid Unicode code point")?,
                            );
                            segment_start = self.position;
                            continue;
                        }
                        _ => return Err("invalid JSON escape".into()),
                    }
                    self.position += 1;
                    segment_start = self.position;
                }
                _ => self.position += 1,
            }
        }
        Err("unterminated JSON string".into())
    }

    fn parse_hex4(&mut self) -> std::result::Result<u16, String> {
        let end = self
            .position
            .checked_add(4)
            .ok_or("invalid Unicode escape")?;
        let bytes = self
            .input
            .get(self.position..end)
            .ok_or("truncated Unicode escape")?;
        let text = std::str::from_utf8(bytes).map_err(|error| error.to_string())?;
        let value = u16::from_str_radix(text, 16).map_err(|error| error.to_string())?;
        self.position = end;
        Ok(value)
    }

    fn parse_number(&mut self) -> std::result::Result<JsonValue, String> {
        let start = self.position;
        while self
            .peek()
            .is_some_and(|byte| matches!(byte, b'0'..=b'9' | b'.' | b'-' | b'+' | b'e' | b'E'))
        {
            self.position += 1;
        }
        let number = std::str::from_utf8(&self.input[start..self.position])
            .map_err(|error| error.to_string())?
            .parse::<f64>()
            .map_err(|error| error.to_string())?;
        Ok(JsonValue::Number(number))
    }

    fn peek(&self) -> Option<u8> {
        self.input.get(self.position).copied()
    }

    fn skip_whitespace(&mut self) {
        while self.peek().is_some_and(|byte| byte.is_ascii_whitespace()) {
            self.position += 1;
        }
    }
}

fn sanitize_filename(value: &str) -> String {
    value
        .chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '_' | '.' | '-') {
                character
            } else {
                '_'
            }
        })
        .collect()
}

fn xml_escape(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

fn structure_command(options: &HashMap<String, String>) -> Result<()> {
    let input_dir = required(options, "input-dir")?;
    let output = required(options, "out")?;
    let mut files = fs::read_dir(input_dir)?
        .filter_map(std::result::Result::ok)
        .map(|entry| entry.path())
        .filter(|path| {
            matches!(
                path.extension()
                    .and_then(|ext| ext.to_str())
                    .map(str::to_ascii_lowercase)
                    .as_deref(),
                Some("pdb" | "cif")
            )
        })
        .collect::<Vec<_>>();
    files.sort();
    if files.is_empty() {
        return Err(format!("no .pdb or .cif files found in {input_dir}").into());
    }
    let mut rows = Vec::new();
    let mut unreadable = 0;
    for path in &files {
        let id = path
            .file_stem()
            .and_then(|stem| stem.to_str())
            .unwrap_or_default();
        match parse_structure(path) {
            Ok(values) if !values.is_empty() => rows.push(structure_row(id, &values)),
            Ok(_) => {
                unreadable += 1;
                eprintln!(
                    "warning: {} contains no readable atom B-factors",
                    path.display()
                );
                rows.push(vec![
                    id.to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                ]);
            }
            Err(error) => {
                unreadable += 1;
                eprintln!("warning: could not read {}: {error}", path.display());
                rows.push(vec![
                    id.to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                    "NA".to_owned(),
                ]);
            }
        }
    }
    write_delimited(
        output,
        ',',
        &[
            "idx",
            "mean_plddt",
            "total_residues",
            "plddt_50",
            "plddt_60",
            "plddt_70",
            "plddt_80",
            "plddt_90",
        ],
        &rows,
    )?;
    println!(
        "Wrote pLDDT metrics for {} structures to {} ({} could not be read)",
        rows.len(),
        output,
        unreadable
    );
    Ok(())
}

fn structure_row(id: &str, residues: &BTreeMap<String, Vec<f64>>) -> Vec<String> {
    let means = residues
        .values()
        .map(|values| values.iter().sum::<f64>() / values.len() as f64)
        .collect::<Vec<_>>();
    let mean = means.iter().sum::<f64>() / means.len() as f64;
    let mut row = vec![id.to_owned(), mean.to_string(), means.len().to_string()];
    for threshold in [50.0, 60.0, 70.0, 80.0, 90.0] {
        row.push(
            means
                .iter()
                .filter(|value| **value > threshold)
                .count()
                .to_string(),
        );
    }
    row
}

fn parse_structure(path: &Path) -> Result<BTreeMap<String, Vec<f64>>> {
    match path
        .extension()
        .and_then(|ext| ext.to_str())
        .unwrap_or_default()
        .to_ascii_lowercase()
        .as_str()
    {
        "pdb" => parse_pdb(path),
        "cif" => parse_cif(path),
        _ => Err(format!("unsupported structure format: {}", path.display()).into()),
    }
}

fn parse_pdb(path: &Path) -> Result<BTreeMap<String, Vec<f64>>> {
    let mut residues: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if !(line.starts_with("ATOM  ") || line.starts_with("HETATM")) || line.len() < 66 {
            continue;
        }
        let chain = line.get(21..22).unwrap_or(" ");
        let residue = line.get(22..27).unwrap_or("").trim();
        if let Ok(bfactor) = line[60..66].trim().parse::<f64>() {
            residues
                .entry(format!("{chain}:{residue}"))
                .or_default()
                .push(bfactor);
        }
    }
    Ok(residues)
}

fn parse_cif(path: &Path) -> Result<BTreeMap<String, Vec<f64>>> {
    let text = fs::read_to_string(path)?;
    parse_cif_text(&text).map_err(|error| error.into())
}

fn parse_cif_text(text: &str) -> std::result::Result<BTreeMap<String, Vec<f64>>, String> {
    let lines = text.lines().collect::<Vec<_>>();
    let mut residues: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let mut index = 0;
    while index < lines.len() {
        if lines[index].trim() != "loop_" {
            index += 1;
            continue;
        }
        index += 1;
        let mut columns = Vec::new();
        while index < lines.len() && lines[index].trim_start().starts_with("_") {
            columns.push(lines[index].trim().to_owned());
            index += 1;
        }
        if !columns
            .iter()
            .any(|column| column.starts_with("_atom_site."))
        {
            continue;
        }
        let find_column = |names: &[&str]| {
            names
                .iter()
                .find_map(|name| columns.iter().position(|column| column == name))
        };
        let b_col = find_column(&["_atom_site.B_iso_or_equiv"]);
        let chain_col = find_column(&["_atom_site.auth_asym_id", "_atom_site.label_asym_id"]);
        let residue_col = find_column(&["_atom_site.auth_seq_id", "_atom_site.label_seq_id"]);
        let insertion_col = find_column(&["_atom_site.pdbx_PDB_ins_code"]);
        let (Some(b_col), Some(chain_col), Some(residue_col)) = (b_col, chain_col, residue_col)
        else {
            return Err("atom_site loop lacks B-factor or residue columns".to_owned());
        };
        while index < lines.len() {
            let trimmed = lines[index].trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                index += 1;
                continue;
            }
            if trimmed == "loop_"
                || trimmed.starts_with("data_")
                || trimmed.starts_with("save_")
                || trimmed.starts_with('_')
            {
                break;
            }
            let fields = cif_tokens(trimmed).map_err(|error| error.to_string())?;
            index += 1;
            if fields.len() != columns.len() {
                continue;
            }
            if let Ok(bfactor) = fields[b_col].parse::<f64>() {
                let chain = clean_cif_value(&fields[chain_col]);
                let residue = clean_cif_value(&fields[residue_col]);
                let insertion = insertion_col
                    .and_then(|column| fields.get(column))
                    .map(|value| clean_cif_value(value))
                    .unwrap_or_default();
                residues
                    .entry(format!("{chain}:{residue}:{insertion}"))
                    .or_default()
                    .push(bfactor);
            }
        }
    }
    Ok(residues)
}

fn cif_tokens(line: &str) -> Result<Vec<String>> {
    let mut tokens = Vec::new();
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch.is_whitespace() {
            continue;
        }
        if ch == '\'' || ch == '"' {
            let mut token = String::new();
            let mut closed = false;
            for next in chars.by_ref() {
                if next == ch {
                    closed = true;
                    break;
                }
                token.push(next);
            }
            if !closed {
                return Err("unterminated quoted mmCIF token".into());
            }
            tokens.push(token);
        } else {
            let mut token = String::from(ch);
            while chars.peek().is_some_and(|next| !next.is_whitespace()) {
                token.push(chars.next().expect("peeked token"));
            }
            tokens.push(token);
        }
    }
    Ok(tokens)
}

fn clean_cif_value(value: &str) -> String {
    if value == "." || value == "?" {
        String::new()
    } else {
        value.to_owned()
    }
}

fn table_command(options: &HashMap<String, String>) -> Result<()> {
    let ids_path = required(options, "ids")?;
    let output = required(options, "out")?;
    let ids = read_delimited(ids_path, '\t')?;
    let id_header = ids.first().ok_or("IDs input is empty")?;
    let id_idx = header_index(id_header, "ID")?;
    let gene_idx = header_index(id_header, "Parent")?;
    let mut records = Vec::new();
    for row in ids.iter().skip(1) {
        if row.len() <= id_idx.max(gene_idx) {
            continue;
        }
        let transcript = row[id_idx].clone();
        let gene = row[gene_idx].clone();
        if !records
            .iter()
            .any(|record: &MetricRecord| record.transcript_id == transcript && record.gene == gene)
        {
            records.push(MetricRecord::new(transcript, gene));
        }
    }

    let mut structure_map = HashMap::new();
    if let Some(path) = options.get("structure-map") {
        for row in read_delimited(path, '\t')?.into_iter().skip(1) {
            if row.len() >= 2 {
                structure_map
                    .entry(row[0].clone())
                    .or_insert_with(|| row[1].clone());
            }
        }
    }
    for record in &mut records {
        record.structure_id = structure_map
            .get(&record.transcript_id)
            .cloned()
            .unwrap_or_else(|| record.transcript_id.clone());
    }

    if let Some(path) = options.get("structures") {
        add_structure_metrics(&mut records, path)?;
    }
    if let Some(path) = options.get("foldseek-csv") {
        add_foldseek_csv(&mut records, path)?;
    } else if options.contains_key("foldseek-pdb") || options.contains_key("foldseek-afsp") {
        if let Some(path) = options.get("foldseek-pdb") {
            add_foldseek_m8(&mut records, path, None, false)?;
        }
        if let Some(path) = options.get("foldseek-afsp") {
            add_foldseek_m8(
                &mut records,
                path,
                options.get("exclude-taxon").map(String::as_str),
                true,
            )?;
        }
    }
    if let Some(path) = options.get("interpro") {
        add_interpro(&mut records, path)?;
    }
    if let Some(path) = options.get("psauron") {
        add_psauron(&mut records, path)?;
    }

    records.sort_by(|left, right| {
        left.gene
            .cmp(&right.gene)
            .then_with(|| left.transcript_id.cmp(&right.transcript_id))
    });
    let mut headers = vec![
        "transcript_id".to_owned(),
        "Gene".to_owned(),
        "structure_id".to_owned(),
    ];
    if let Some(path) = options.get("structures") {
        let structure_header = read_delimited(path, ',')?
            .into_iter()
            .next()
            .ok_or("structure metrics input is empty")?;
        for column in [
            "ptm",
            "mean_plddt",
            "total_residues",
            "plddt_70",
            "plddt_80",
        ] {
            if structure_header
                .iter()
                .any(|name| name == column || (column == "mean_plddt" && name == "mean_plddt_cif"))
            {
                headers.push(column.to_owned());
            }
        }
    }
    if options.contains_key("foldseek-csv")
        || options.contains_key("foldseek-pdb")
        || options.contains_key("foldseek-afsp")
    {
        headers.extend([
            "bits.pdb".to_owned(),
            "bits.sp".to_owned(),
            "bits.max".to_owned(),
        ]);
    }
    if options.contains_key("interpro") {
        headers.push("total_domain_length".to_owned());
    }
    if options.contains_key("psauron") {
        headers.push("in_frame_score".to_owned());
    }
    let rows = records
        .iter()
        .map(|record| record.to_row(&headers))
        .collect::<Vec<_>>();
    let headers_ref = headers.iter().map(String::as_str).collect::<Vec<_>>();
    write_delimited(output, '\t', &headers_ref, &rows)?;
    println!(
        "Wrote metrics for {} transcripts in {} genes to {}",
        records.len(),
        records
            .iter()
            .map(|record| record.gene.as_str())
            .collect::<HashSet<_>>()
            .len(),
        output
    );
    Ok(())
}

#[derive(Clone)]
struct MetricRecord {
    transcript_id: String,
    gene: String,
    structure_id: String,
    ptm: Option<String>,
    mean_plddt: Option<String>,
    total_residues: Option<String>,
    plddt_70: Option<String>,
    plddt_80: Option<String>,
    bits_pdb: Option<f64>,
    bits_sp: Option<f64>,
    total_domain_length: Option<usize>,
    in_frame_score: Option<f64>,
}

impl MetricRecord {
    fn new(transcript_id: String, gene: String) -> Self {
        Self {
            structure_id: transcript_id.clone(),
            transcript_id,
            gene,
            ptm: None,
            mean_plddt: None,
            total_residues: None,
            plddt_70: None,
            plddt_80: None,
            bits_pdb: None,
            bits_sp: None,
            total_domain_length: None,
            in_frame_score: None,
        }
    }

    fn to_row(&self, headers: &[String]) -> Vec<String> {
        headers
            .iter()
            .map(|header| match header.as_str() {
                "transcript_id" => self.transcript_id.clone(),
                "Gene" => self.gene.clone(),
                "structure_id" => self.structure_id.clone(),
                "ptm" => self.ptm.clone().unwrap_or_else(|| "NA".into()),
                "mean_plddt" => self.mean_plddt.clone().unwrap_or_else(|| "NA".into()),
                "total_residues" => self.total_residues.clone().unwrap_or_else(|| "NA".into()),
                "plddt_70" => self.plddt_70.clone().unwrap_or_else(|| "NA".into()),
                "plddt_80" => self.plddt_80.clone().unwrap_or_else(|| "NA".into()),
                "bits.pdb" => fmt_option(self.bits_pdb),
                "bits.sp" => fmt_option(self.bits_sp),
                "bits.max" => fmt_option(match (self.bits_pdb, self.bits_sp) {
                    (Some(left), Some(right)) => Some(left.max(right)),
                    (left, right) => left.or(right),
                }),
                "total_domain_length" => self
                    .total_domain_length
                    .map(|value| value.to_string())
                    .unwrap_or_else(|| "NA".into()),
                "in_frame_score" => fmt_option(self.in_frame_score),
                _ => unreachable!("output header is defined locally"),
            })
            .collect()
    }
}

fn fmt_option(value: Option<f64>) -> String {
    value
        .map(|number| number.to_string())
        .unwrap_or_else(|| "NA".to_owned())
}

fn header_index(header: &[String], name: &str) -> Result<usize> {
    header
        .iter()
        .position(|column| column == name)
        .ok_or_else(|| format!("input is missing required column {name:?}").into())
}

fn clean_id(value: &str) -> String {
    let basename = Path::new(value)
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or(value);
    let mut id = basename.to_owned();
    for suffix in [".cif.gz", ".pdb.gz", ".json.gz", ".cif", ".pdb", ".json"] {
        if id.to_ascii_lowercase().ends_with(suffix) {
            id.truncate(id.len() - suffix.len());
            break;
        }
    }
    for marker in ["_scores_rank_", "_unrelaxed_rank_", "_relaxed_rank_"] {
        if let Some(position) = id.find(marker) {
            id.truncate(position);
            break;
        }
    }
    if let Some(position) = id.find("_sample_") {
        if id[position + 8..].chars().all(|ch| ch.is_ascii_digit()) {
            id.truncate(position);
        }
    }
    id
}

fn add_structure_metrics(records: &mut [MetricRecord], path: &str) -> Result<()> {
    let rows = read_delimited(path, ',')?;
    let header = rows.first().ok_or("structure metrics input is empty")?;
    let id_col = header
        .iter()
        .position(|name| name == "idx" || name == "short_id")
        .ok_or("structure metrics needs an idx or short_id column")?;
    let mut values: HashMap<String, Vec<String>> = HashMap::new();
    let file_name_col = header.iter().position(|name| name == "file_name");
    let file_type_col = header.iter().position(|name| name == "file_type");
    for row in rows.iter().skip(1) {
        if row.len() <= id_col {
            continue;
        }
        if let Some(file_name_col) = file_name_col {
            if let Some(file_name) = row.get(file_name_col) {
                if rank_number(file_name).is_some_and(|rank| rank != 1) {
                    continue;
                }
            }
        }
        let id = clean_id(&row[id_col]);
        let prefer_json = file_type_col
            .and_then(|column| row.get(column))
            .is_some_and(|value| value == "json");
        match values.get(&id) {
            None => {
                values.insert(id, row.clone());
            }
            Some(existing) if prefer_json => {
                let existing_is_json = file_type_col
                    .and_then(|column| existing.get(column))
                    .is_some_and(|value| value == "json");
                if !existing_is_json {
                    values.insert(id, row.clone());
                }
            }
            _ => {}
        }
    }
    for record in records {
        if let Some(row) = values.get(&record.structure_id) {
            record.ptm = column_value(header, row, "ptm");
            record.mean_plddt = column_value(header, row, "mean_plddt")
                .or_else(|| column_value(header, row, "mean_plddt_cif"));
            record.total_residues = column_value(header, row, "total_residues");
            record.plddt_70 = column_value(header, row, "plddt_70");
            record.plddt_80 = column_value(header, row, "plddt_80");
        }
    }
    Ok(())
}

fn rank_number(file_name: &str) -> Option<u64> {
    let (_, rank_and_suffix) = file_name.split_once("_rank_")?;
    let digits = rank_and_suffix
        .chars()
        .take_while(|character| character.is_ascii_digit())
        .collect::<String>();
    digits.parse().ok()
}

fn column_value(header: &[String], row: &[String], name: &str) -> Option<String> {
    header
        .iter()
        .position(|column| column == name)
        .and_then(|index| row.get(index))
        .filter(|value| !value.is_empty() && *value != "NA")
        .cloned()
}

fn add_foldseek_csv(records: &mut [MetricRecord], path: &str) -> Result<()> {
    let rows = read_delimited(path, ',')?;
    let header = rows.first().ok_or("Foldseek CSV input is empty")?;
    let id_col = header_index(header, "idx")?;
    let pdb_col = header_index(header, "bits.pdb")?;
    let sp_col = header_index(header, "bits.sp")?;
    let mut values = HashMap::new();
    for row in rows.iter().skip(1) {
        if row.len() <= id_col.max(pdb_col).max(sp_col) {
            continue;
        }
        values.insert(
            clean_id(&row[id_col]),
            (
                parse_nonnegative(&row[pdb_col]),
                parse_nonnegative(&row[sp_col]),
            ),
        );
    }
    for record in records {
        if let Some((pdb, sp)) = values.get(&record.structure_id) {
            record.bits_pdb = *pdb;
            record.bits_sp = *sp;
        }
    }
    Ok(())
}

fn add_foldseek_m8(
    records: &mut [MetricRecord],
    path: &str,
    exclude_taxon: Option<&str>,
    is_sp: bool,
) -> Result<()> {
    let mut best: HashMap<String, (f64, f64)> = HashMap::new();
    for row in read_delimited(path, '\t')? {
        if row.len() < 14 {
            continue;
        }
        let evalue = match row[12].parse::<f64>() {
            Ok(value) if value < 1e-5 => value,
            _ => continue,
        };
        if exclude_taxon.is_some_and(|taxon| row.get(15).is_some_and(|name| name == taxon)) {
            continue;
        }
        let bits = match parse_nonnegative(&row[13]) {
            Some(value) => value,
            None => continue,
        };
        let id = clean_id(&row[0]);
        if best
            .get(&id)
            .is_none_or(|(old_evalue, _)| evalue < *old_evalue)
        {
            best.insert(id, (evalue, bits));
        }
    }
    for record in records {
        if let Some((_, bits)) = best.get(&record.structure_id) {
            if is_sp {
                record.bits_sp = Some(*bits);
            } else {
                record.bits_pdb = Some(*bits);
            }
        }
    }
    Ok(())
}

fn parse_nonnegative(value: &str) -> Option<f64> {
    value
        .parse::<f64>()
        .ok()
        .filter(|number| *number >= 0.0 && number.is_finite())
}

fn foldseek_batch_command(options: &HashMap<String, String>) -> Result<()> {
    let pdb_dir = required(options, "pdb-dir")?;
    let afsp_dir = required(options, "afsp-dir")?;
    let output = required(options, "out")?;
    let exclude_taxon = options
        .get("exclude-taxon")
        .map(String::as_str)
        .unwrap_or("Oryza sativa Japonica Group");
    let columns = [
        "query",
        "target",
        "alntmscore",
        "lddt",
        "fident",
        "alnlen",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "tstart",
        "tend",
        "evalue",
        "bits",
        "taxid",
        "taxname",
        "taxlineage",
    ];
    let pdb = read_foldseek_directory(pdb_dir, None, &columns)?;
    let afsp = read_foldseek_directory(afsp_dir, Some(exclude_taxon), &columns)?;
    let mut ids = pdb.keys().chain(afsp.keys()).cloned().collect::<Vec<_>>();
    ids.sort();
    ids.dedup();
    let mut headers = vec!["idx".to_owned()];
    headers.extend(columns.iter().map(|column| format!("{column}.pdb")));
    headers.extend(columns.iter().map(|column| format!("{column}.sp")));
    let rows = ids
        .iter()
        .map(|id| {
            let mut row = vec![id.clone()];
            row.extend(foldseek_hit_fields(pdb.get(id), columns.len()));
            row.extend(foldseek_hit_fields(afsp.get(id), columns.len()));
            row
        })
        .collect::<Vec<_>>();
    let header_refs = headers.iter().map(String::as_str).collect::<Vec<_>>();
    write_delimited(output, ',', &header_refs, &rows)?;
    println!(
        "Merged Foldseek results for {} queries into {output}",
        ids.len()
    );
    Ok(())
}

fn read_foldseek_directory(
    directory: &str,
    exclude_taxon: Option<&str>,
    columns: &[&str],
) -> Result<HashMap<String, Vec<String>>> {
    let mut files = fs::read_dir(directory)?
        .filter_map(std::result::Result::ok)
        .map(|entry| entry.path())
        .filter(|path| path.extension().and_then(|value| value.to_str()) == Some("m8"))
        .collect::<Vec<_>>();
    files.sort();
    let mut hits = HashMap::new();
    for path in files {
        let filename = path
            .file_name()
            .and_then(|value| value.to_str())
            .unwrap_or_default();
        let id = filename.strip_suffix(".m8").unwrap_or(filename).to_owned();
        let contents = fs::read_to_string(&path)?;
        let mut best: Option<(f64, Vec<String>)> = None;
        for line in contents.lines().filter(|line| !line.trim().is_empty()) {
            let fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
            if fields.len() < columns.len() {
                continue;
            }
            let Ok(evalue) = fields[12].parse::<f64>() else {
                continue;
            };
            if !evalue.is_finite()
                || evalue < 0.0
                || evalue >= 1e-5
                || exclude_taxon.is_some_and(|taxon| fields[15] == taxon)
            {
                continue;
            }
            if best
                .as_ref()
                .is_none_or(|(best_evalue, _)| evalue < *best_evalue)
            {
                best = Some((evalue, fields.into_iter().take(columns.len()).collect()));
            }
        }
        if let Some((_, fields)) = best {
            hits.insert(id, fields);
        } else {
            hits.insert(id, vec!["NA".to_owned(); columns.len()]);
        }
    }
    Ok(hits)
}

fn foldseek_hit_fields(hit: Option<&Vec<String>>, length: usize) -> Vec<String> {
    hit.cloned()
        .unwrap_or_else(|| vec!["NA".to_owned(); length])
}

fn add_interpro(records: &mut [MetricRecord], path: &str) -> Result<()> {
    let mut intervals: HashMap<String, DomainIntervals> = HashMap::new();
    for row in read_delimited(path, '\t')? {
        if row.len() <= 11 {
            continue;
        }
        let (Ok(start), Ok(end)) = (row[6].parse::<i64>(), row[7].parse::<i64>()) else {
            continue;
        };
        if start > end {
            continue;
        }
        let pair = intervals.entry(row[0].clone()).or_default();
        if row[11].starts_with("IPR") {
            pair.0.push((start, end));
        } else if row[3].contains("Pfam") {
            pair.1.push((start, end));
        }
    }
    let lengths = intervals
        .into_iter()
        .map(|(id, (interpro, pfam))| (id, merge_length(&interpro).max(merge_length(&pfam))))
        .collect::<HashMap<_, _>>();
    for record in records {
        record.total_domain_length = lengths
            .get(&record.transcript_id)
            .or_else(|| lengths.get(&record.structure_id))
            .copied();
    }
    Ok(())
}

fn merge_length(intervals: &[Interval]) -> usize {
    if intervals.is_empty() {
        return 0;
    }
    let mut sorted = intervals.to_vec();
    sorted.sort_unstable();
    let (mut start, mut end) = sorted[0];
    let mut total = 0_i64;
    for &(next_start, next_end) in &sorted[1..] {
        if next_start <= end {
            end = end.max(next_end);
        } else {
            total += end - start + 1;
            start = next_start;
            end = next_end;
        }
    }
    total += end - start + 1;
    total.max(0) as usize
}

fn add_psauron(records: &mut [MetricRecord], path: &str) -> Result<()> {
    let rows = read_delimited(path, ',')?;
    let header_row_index = rows
        .iter()
        .position(|row| row.iter().any(|cell| cell == "description"))
        .ok_or("PSAURON input has no description header")?;
    let header = &rows[header_row_index];
    let id_col = header_index(header, "description")?;
    let score_col = header_index(header, "in-frame_score")?;
    let mut scores: HashMap<String, f64> = HashMap::new();
    for row in rows.iter().skip(header_row_index + 1) {
        if row.len() <= id_col.max(score_col) {
            continue;
        }
        if let Ok(score) = row[score_col].parse::<f64>() {
            scores
                .entry(row[id_col].clone())
                .and_modify(|current| *current = current.max(score))
                .or_insert(score);
        }
    }
    for record in records {
        record.in_frame_score = scores
            .get(&record.transcript_id)
            .or_else(|| scores.get(&record.structure_id))
            .copied();
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quoted_delimited_fields_support_embedded_delimiters() {
        assert_eq!(
            split_delimited("\"a,b\",c,\"d\"\"e\"", ',').unwrap(),
            vec!["a,b", "c", "d\"e"]
        );
    }

    #[test]
    fn interval_length_merges_overlaps_but_not_adjacency() {
        assert_eq!(merge_length(&[(1, 5), (4, 8), (9, 10)]), 10);
    }

    #[test]
    fn structure_metrics_average_atoms_within_residue_first() {
        let residues = BTreeMap::from([
            ("A:1".to_owned(), vec![40.0, 60.0]),
            ("A:2".to_owned(), vec![81.0]),
        ]);
        let row = structure_row("model", &residues);
        assert_eq!(row[1], "65.5");
        assert_eq!(row[2], "2");
        assert_eq!(row[3], "1");
        assert_eq!(row[4], "1");
        assert_eq!(row[5], "1");
    }

    #[test]
    fn pdb_parser_groups_atoms_by_chain_and_residue() {
        let path = test_file(
            "pdb",
            "ATOM      1  CA  ALA A   1      11.104  13.207  14.304  1.00 40.00           C\n\
             ATOM      2  CB  ALA A   1      12.104  13.207  14.304  1.00 60.00           C\n\
             ATOM      3  CA  GLY B   1      11.104  13.207  14.304  1.00 80.00           C\n",
        );
        let residues = parse_pdb(&path).unwrap();
        assert_eq!(residues.len(), 2);
        assert_eq!(residues["A:1"].as_slice(), &[40.0, 60.0]);
        assert_eq!(residues["B:1"].as_slice(), &[80.0]);
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn cif_parser_uses_auth_chain_and_residue_with_insertion_code() {
        let path = test_file(
            "cif",
            "data_test\n\
             loop_\n\
             _atom_site.B_iso_or_equiv\n\
             _atom_site.auth_asym_id\n\
             _atom_site.auth_seq_id\n\
             _atom_site.pdbx_PDB_ins_code\n\
             40.0 A 10 ?\n\
             60.0 A 10 ?\n\
             90.0 B 10 A\n\
             #\n",
        );
        let residues = parse_cif(&path).unwrap();
        assert_eq!(residues.len(), 2);
        assert_eq!(residues["A:10:"].as_slice(), &[40.0, 60.0]);
        assert_eq!(residues["B:10:A"].as_slice(), &[90.0]);
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn gff_simplification_keeps_only_supported_attributes_in_order() {
        let line = "1\tsrc\tmRNA\t1\t20\t.\t+\t.\tID=t1;Note=discard;Parent=g1;Name=n;protein_id=p;transcript_id=t1";
        assert_eq!(
            simplify_gff_line(line).unwrap(),
            "1\tsrc\tmRNA\t1\t20\t.\t+\t.\tID=t1;Parent=g1;Name=n;protein_id=p;transcript_id=t1"
        );
        assert!(simplify_gff_line("not a GFF record").is_none());
    }

    #[test]
    fn chromosome_renaming_only_changes_numeric_one_through_twelve() {
        assert_eq!(renamed_seqid("1").as_deref(), Some("chr01"));
        assert_eq!(renamed_seqid("12").as_deref(), Some("chr12"));
        assert!(renamed_seqid("0").is_none());
        assert!(renamed_seqid("13").is_none());
        assert!(renamed_seqid("chr1").is_none());
    }

    #[test]
    fn gff_attribute_parser_uses_first_matching_key() {
        let attributes = parse_gff_attributes("ID=tx1;Parent=g1;ID=tx2");
        assert_eq!(attributes["ID"], "tx1");
        assert_eq!(attributes["Parent"], "g1");
    }

    #[test]
    fn plot_helpers_escape_svg_content_and_identify_sources() {
        assert_eq!(xml_escape("A&B <gene>"), "A&amp;B &lt;gene&gt;");
        assert_eq!(source_for_transcript("OsNip_001"), "Gramene");
        assert_eq!(source_for_transcript("LOC_Os01"), "RGAP");
        assert_eq!(source_for_transcript("Os01t0001"), "RAPDB");
        assert_eq!(source_for_transcript("other"), "Other");
    }

    #[test]
    fn colabfold_json_parser_reads_nested_ptm_plddt_and_unicode_escapes() {
        let (ptm, scores) = parse_json_structure(
            r#"{"metadata":{"name":"\u03b1","ptm":0.76},"plddt":[49.5,70,91]}"#,
        )
        .unwrap();
        assert_eq!(ptm, Some(0.76));
        assert_eq!(scores, vec![49.5, 70.0, 91.0]);
    }

    #[test]
    fn recursive_structure_scan_reports_json_metrics_and_metadata() {
        let path = test_file(
            "json",
            r#"{"model":"ColabFold","ptm":0.82,"plddt":[50,80,95]}"#,
        );
        let metric = parse_structure_file(&path);
        assert_eq!(metric.idx, path.file_stem().unwrap().to_string_lossy());
        assert_eq!(metric.source, "colabfold");
        assert_eq!(metric.ptm, Some(0.82));
        assert_eq!(metric.total_residues, Some(3));
        assert_eq!(
            metric.plddt_counts,
            [Some(2), Some(2), Some(2), Some(1), Some(1)]
        );
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn foldseek_directory_keeps_best_eligible_hit() {
        let directory =
            env::temp_dir().join(format!("genestructor-foldseek-{}", std::process::id()));
        fs::create_dir_all(&directory).unwrap();
        let path = directory.join("query.m8");
        let line = |target: &str, evalue: &str, bits: &str, taxname: &str| {
            [
                "query", target, "0.5", "0.4", "0.3", "100", "0", "0", "1", "100", "1", "100",
                evalue, bits, "1", taxname, "lineage",
            ]
            .join("\t")
        };
        fs::write(
            &path,
            format!(
                "{}\n{}\n{}\n",
                line("bad-evalue", "1e-3", "100", "other"),
                line("self-hit", "1e-20", "200", "self"),
                line("best", "1e-30", "300", "other")
            ),
        )
        .unwrap();
        let columns = [
            "query",
            "target",
            "alntmscore",
            "lddt",
            "fident",
            "alnlen",
            "mismatch",
            "gapopen",
            "qstart",
            "qend",
            "tstart",
            "tend",
            "evalue",
            "bits",
            "taxid",
            "taxname",
            "taxlineage",
        ];
        let results =
            read_foldseek_directory(directory.to_str().unwrap(), Some("self"), &columns).unwrap();
        assert_eq!(results["query"][1], "best");
        assert_eq!(results["query"][13], "300");
        fs::remove_dir_all(directory).unwrap();
    }

    fn test_file(extension: &str, content: &str) -> std::path::PathBuf {
        let path = env::temp_dir().join(format!(
            "genestructor-metrics-{}-{}.{}",
            std::process::id(),
            extension,
            extension
        ));
        fs::write(&path, content).unwrap();
        path
    }
}
