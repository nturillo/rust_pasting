mod pasting;
use pasting::get_all_pastes;

fn main() {
    let cases = vec![14];

    for case in cases {
        let infile = format!("../j4k5/Pj4k5n{case}.txt");
        let outdir= format!("../pastings/case{case}");

        get_all_pastes(&infile, &outdir, case - 11).expect("Failed to get all pastes");
    }
}