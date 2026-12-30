use std::process::Command;

fn answer(problem: &str, args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_many-digits"))
        .arg(problem)
        .args(args)
        .output()
        .unwrap();
    assert!(output.status.success(), "{problem}: {:?}", output.stderr);
    String::from_utf8(output.stdout).unwrap().trim_end().into()
}

#[test]
fn published_answers() {
    let answers = "5645109298 9301913671 9094952410 0891129268 3313036085 1237676104
    9679087443 9539537434 9999999999 0000000000 5603103379 8334468080
    9452215206 9999999999 6102285184 4673949577 9992228377 9159655941
    0204081880 8 3029640012 4078390263 9433912411 1014362014";
    for (i, expected) in answers.split_whitespace().enumerate() {
        let problem = format!("C{:02}", i + 1);
        assert_eq!(answer(&problem, &["10"]), expected, "{problem}");
        let repeated = answer(&problem, &["10", "--iterations", "3"]);
        assert_eq!(repeated, expected, "{problem} repeated");
    }
    assert_eq!(answer("C14", &["10", "--printed"]), "8985176232");
    let repeated = answer("C14", &["10", "--printed", "--iterations", "2"]);
    assert_eq!(repeated, "8985176232");
    assert_eq!(answer("C16", &["100"]).len(), 100);
}
