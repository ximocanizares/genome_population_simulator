use std::process::Command;

fn gps(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gps"))
        .args(args)
        .output()
        .expect("the gps binary runs")
}

#[test]
fn version_prints_the_crate_version() {
    for flag in ["--version", "-V"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            format!("gps {}\n", env!("CARGO_PKG_VERSION")),
            "flag: {flag}"
        );
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

#[test]
fn help_prints_the_usage_on_stdout() {
    for flag in ["--help", "-h"] {
        let output = gps(&[flag]);
        assert!(output.status.success(), "flag: {flag}");
        let stdout = String::from_utf8(output.stdout).unwrap();
        assert!(stdout.starts_with("gps: "), "flag: {flag}");
        assert!(stdout.contains("--version"), "flag: {flag}");
        assert!(output.stderr.is_empty(), "flag: {flag}");
    }
}

#[test]
fn an_unknown_argument_fails_with_the_usage_on_stderr() {
    for args in [&[][..], &["run"], &["--version", "--help"]] {
        let output = gps(args);
        assert_eq!(output.status.code(), Some(2), "args: {args:?}");
        assert!(output.stdout.is_empty(), "args: {args:?}");
        assert!(
            String::from_utf8(output.stderr).unwrap().contains("--help"),
            "args: {args:?}"
        );
    }
}
