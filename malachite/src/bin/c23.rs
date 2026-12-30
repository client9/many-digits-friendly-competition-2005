fn main() {
    many_digits::run(
        std::iter::once(env!("CARGO_BIN_NAME").to_string())
            .chain(std::env::args().skip(1))
            .collect(),
    );
}
