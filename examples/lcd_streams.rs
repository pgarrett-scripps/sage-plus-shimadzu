//! Lists the OLE2 storages and streams of an .lcd file with their sizes (format study aid).
fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: lcd_streams FILE.lcd");
    let c = cfb::open(&path).expect("open");
    for e in c.walk() {
        println!(
            "{:>12} {}{}",
            e.len(),
            e.path().display(),
            if e.is_storage() { "/" } else { "" }
        );
    }
}
