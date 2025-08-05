mod pasting;
use pasting::get_all_pastes;
use clap::Parser;

// cli args
#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
struct Args {
    /// Input file containing graphs
    #[clap(short, long)]
    infile: String,

    /// Output directory for pastings
    #[clap(short, long)]
    outdir: String,
}

fn main() {
    let args = Args::parse();

    let infile = args.infile; // file containing graphs to paste together
    let outdir = args.outdir; // directory to write pastes to

    get_all_pastes(&infile, &outdir).expect("Failed to get all pastes");
}