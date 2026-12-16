// src/io/cif/syntax.rs
//
// The text of a CIF: words, quoted strings, text blocks and comments, and the
// data blocks with their single items and loops. Nothing here knows what a
// tag means. Loops are filled by counting columns, as the format says, not
// by lines.

use std::collections::HashMap;

/// One word of a CIF. `line` counts from 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Value<'a> {
    pub text: &'a str,
    /// Written in quotes or as a text block, so `?` and `.` are just text.
    pub quoted: bool,
    pub line: usize,
}

impl<'a> Value<'a> {
    /// The text, or None for the CIF's "unknown" (`?`) and "none" (`.`).
    pub fn known(&self) -> Option<&'a str> {
        (self.quoted || !matches!(self.text, "?" | "." | "")).then_some(self.text)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Token<'a> {
    Tag(&'a str),
    Value(Value<'a>),
    Loop,
    Data(&'a str),
    /// `save_`, `global_` or `stop_`: ends a loop, otherwise ignored.
    Other,
}

struct Tokens<'a> {
    text: &'a str,
    pos: usize,
    line: usize,
}

impl<'a> Tokens<'a> {
    fn new(text: &'a str) -> Self {
        Tokens { text: text.strip_prefix('\u{feff}').unwrap_or(text), pos: 0, line: 0 }
    }

    /// Where the current line ends (its newline, or the end of the text).
    fn line_end(&self) -> usize {
        self.text[self.pos..].find('\n').map_or(self.text.len(), |i| self.pos + i)
    }

    /// A `;` in the first column opens a text block, which runs to the next
    /// line that starts with `;`. Only newlines are looked at inside: such a
    /// block can hold 100,000 lines of reflections.
    fn text_block(&mut self) -> Token<'a> {
        let (line, start) = (self.line, self.pos + 1);
        let rest = &self.text[start..];
        let (body, next) = match rest.find("\n;") {
            Some(i) => (&rest[..i], start + i + 2),
            None => (rest, self.text.len()),
        };
        self.line += self.text[self.pos..next].bytes().filter(|&b| b == b'\n').count();
        self.pos = next;
        Token::Value(Value { text: body.trim(), quoted: true, line })
    }

    fn quoted(&mut self, quote: u8) -> Token<'a> {
        let (line, start, end) = (self.line, self.pos + 1, self.line_end());
        let bytes = self.text.as_bytes();
        // The closing quote is one followed by a space: 'O5'' is O5'.
        let close = (start..end).find(|&i| bytes[i] == quote && bytes.get(i + 1).is_none_or(|b| b.is_ascii_whitespace()));
        // Never closed: the rest of the line is meant.
        self.pos = close.map_or(end, |i| i + 1);
        Token::Value(Value { text: self.text[start..close.unwrap_or(end)].trim(), quoted: true, line })
    }
}

impl<'a> Iterator for Tokens<'a> {
    type Item = Token<'a>;

    fn next(&mut self) -> Option<Token<'a>> {
        let bytes = self.text.as_bytes();
        loop {
            let &b = bytes.get(self.pos)?;
            match b {
                b'\n' => {
                    self.line += 1;
                    self.pos += 1;
                }
                b';' if self.pos == 0 || bytes[self.pos - 1] == b'\n' => return Some(self.text_block()),
                b if b.is_ascii_whitespace() => self.pos += 1,
                b'#' => self.pos = self.line_end(),
                b'\'' | b'"' => return Some(self.quoted(b)),
                _ => break,
            }
        }
        let start = self.pos;
        let len = bytes[start..].iter().position(|b| b.is_ascii_whitespace()).unwrap_or(bytes.len() - start);
        self.pos = start + len;
        let word = &self.text[start..self.pos];
        let starts = |p: &str| word.get(..p.len()).is_some_and(|w| w.eq_ignore_ascii_case(p));
        Some(if word.starts_with('_') {
            Token::Tag(word)
        } else if word.eq_ignore_ascii_case("loop_") {
            Token::Loop
        } else if starts("data_") {
            Token::Data(&word[5..])
        } else if starts("save_") || word.eq_ignore_ascii_case("global_") || word.eq_ignore_ascii_case("stop_") {
            Token::Other
        } else {
            Token::Value(Value { text: word, quoted: false, line: self.line })
        })
    }
}

/// Tags are compared in lower case, with the dot of newer dictionaries
/// (`_atom_site_moment.label`) as an underscore.
fn tag_key(tag: &str) -> String {
    tag.to_ascii_lowercase().replace('.', "_")
}

/// A loop: its tags (as [`tag_key`] writes them) and its rows.
#[derive(Clone, Debug, Default)]
pub(super) struct Table<'a> {
    pub tags: Vec<String>,
    pub rows: Vec<Vec<Value<'a>>>,
    /// The values do not fill whole rows: rows were taken line by line.
    pub uneven: bool,
}

impl<'a> Table<'a> {
    pub fn column(&self, tag: &str) -> Option<usize> {
        self.tags.iter().position(|t| t == tag)
    }

    /// The value of `column` in `row`, if there is one and it is known.
    pub fn get(row: &[Value<'a>], column: Option<usize>) -> Option<&'a str> {
        row.get(column?)?.known()
    }
}

/// One `data_` block.
#[derive(Debug, Default)]
pub(super) struct Block<'a> {
    pub name: &'a str,
    pub items: HashMap<String, Value<'a>>,
    pub loops: Vec<Table<'a>>,
}

impl<'a> Block<'a> {
    /// The known value of the first of `tags` that has one.
    pub fn item(&self, tags: &[&str]) -> Option<&'a str> {
        tags.iter().find_map(|t| self.items.get(*t)?.known())
    }

    /// The loop holding `tag`. A quantity with a single value may be written
    /// without a loop: that is a table of one row.
    pub fn table(&self, tag: &str) -> Option<std::borrow::Cow<'_, Table<'a>>> {
        use std::borrow::Cow;
        if let Some(t) = self.loops.iter().find(|t| t.column(tag).is_some()) {
            return Some(Cow::Borrowed(t));
        }
        self.items.get(tag)?;
        let (tags, row) = self.items.iter().map(|(k, v)| (k.clone(), *v)).unzip();
        Some(Cow::Owned(Table { tags, rows: vec![row], uneven: false }))
    }
}

/// True for a column of symmetry operations.
fn is_operation(tag: &str) -> bool {
    tag.ends_with("_xyz")
}

/// The rows of a loop of `n` columns, and whether the count did not fit.
fn into_rows(n: usize, values: Vec<Value>) -> (Vec<Vec<Value>>, bool) {
    if values.len().is_multiple_of(n) {
        return (values.chunks(n).map(|r| r.to_vec()).collect(), false);
    }
    // Some row misses a value or has one too many. Counting on would shift
    // every later row, so trust the lines instead.
    let mut rows: Vec<Vec<Value>> = Vec::new();
    for v in values {
        match rows.last_mut() {
            Some(r) if r[0].line == v.line => r.push(v),
            _ => rows.push(vec![v]),
        }
    }
    (rows, true)
}

/// Split a CIF into its data blocks. Loops for which `wanted` (given their
/// tags) is false are passed over.
pub(super) fn blocks<'a>(text: &'a str, wanted: impl Fn(&str) -> bool) -> Vec<Block<'a>> {
    let mut out: Vec<Block> = vec![Block::default()];
    let mut tokens = Tokens::new(text).peekable();
    while let Some(token) = tokens.next() {
        match token {
            Token::Data(name) => out.push(Block { name, ..Default::default() }),
            Token::Tag(tag) => {
                if let Some(Token::Value(mut v)) = tokens.peek().copied() {
                    tokens.next();
                    // A symbol written without its quotes: P 21/c.
                    while let Some(Token::Value(w)) = tokens.peek().copied() {
                        if v.quoted || w.quoted || w.line != v.line {
                            break;
                        }
                        tokens.next();
                        v.text = span(text, v.text, w.text);
                    }
                    if let Some(b) = out.last_mut() {
                        b.items.entry(tag_key(tag)).or_insert(v);
                    }
                }
            }
            Token::Loop => {
                let mut tags = Vec::new();
                while let Some(Token::Tag(t)) = tokens.peek() {
                    tags.push(tag_key(t));
                    tokens.next();
                }
                let keep = tags.iter().any(|t| wanted(t));
                let mut values: Vec<Value> = Vec::new();
                while let Some(Token::Value(mut v)) = tokens.peek().copied() {
                    tokens.next();
                    if !keep {
                        continue;
                    }
                    let column = values.len() % tags.len();
                    if tags.get(column).is_some_and(|t| is_operation(t)) && !v.quoted {
                        // "x, y, z" without quotes is one operation in three words.
                        while let Some(Token::Value(w)) = tokens.peek().copied() {
                            if w.quoted || w.line != v.line || !continues(v.text, w.text) {
                                break;
                            }
                            tokens.next();
                            v.text = span(text, v.text, w.text);
                        }
                    }
                    values.push(v);
                }
                if !values.is_empty() {
                    let (rows, uneven) = into_rows(tags.len(), values);
                    if let Some(b) = out.last_mut() {
                        b.loops.push(Table { tags, rows, uneven });
                    }
                }
            }
            Token::Value(_) | Token::Other => {}
        }
    }
    out
}

/// Whether `next` still belongs to the unquoted operation `op`.
fn continues(op: &str, next: &str) -> bool {
    let unfinished = op.matches(',').count() < 2 || op.ends_with([',', '+', '-', '*', '/']);
    unfinished || (next.starts_with(['+', '-', ',']) && next.matches(',').count() <= 1 && !next.contains(['x', 'y', 'z', 'X', 'Y', 'Z']))
}

/// The stretch of `text` from the start of `from` to the end of `to`.
fn span<'a>(text: &'a str, from: &'a str, to: &'a str) -> &'a str {
    let at = |s: &str| s.as_ptr() as usize - text.as_ptr() as usize;
    &text[at(from)..at(to) + to.len()]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str) -> Vec<Block<'_>> {
        blocks(text, |t| t != "_junk")
    }

    fn cells<'a>(t: &Table<'a>) -> Vec<Vec<&'a str>> {
        t.rows.iter().map(|r| r.iter().map(|v| v.text).collect()).collect()
    }

    #[test]
    fn words_quotes_blocks_and_comments() {
        let b = read("data_x # c\n_a 'it''s b'\n_b\n;line 1\n_c 5\n;\n_D.e O#1\n_f 'x\n_g P 21/c\n_h ?\n_i '?'\n");
        let b = &b[1];
        assert_eq!(b.name, "x");
        assert_eq!(b.item(&["_a"]), Some("it''s b"));
        assert_eq!(b.item(&["_b"]), Some("line 1\n_c 5"));
        assert_eq!(b.item(&["_c"]), None);
        assert_eq!(b.item(&["_d_e"]), Some("O#1"));
        assert_eq!(b.item(&["_f"]), Some("x"));
        assert_eq!(b.item(&["_g"]), Some("P 21/c"));
        assert_eq!(b.item(&["_h"]), None);
        assert_eq!(b.item(&["_i"]), Some("?"));
    }

    #[test]
    fn loops_count_columns_not_lines() {
        let b = read("data_x\nloop_\n_p\n_q\n1 2 3\n4\n;five\n;\n6\n_r 7\nloop_\n_junk\n1 2\nloop_ _s 8 9\ndata_y\n");
        assert_eq!(b.len(), 3);
        assert_eq!(b[1].loops.len(), 2);
        assert_eq!(cells(&b[1].loops[0]), [["1", "2"], ["3", "4"], ["five", "6"]]);
        assert_eq!(b[1].item(&["_r"]), Some("7"));
        assert_eq!(cells(&b[1].loops[1]), [["8"], ["9"]]);
    }

    #[test]
    fn a_short_row_does_not_shift_the_others() {
        let b = read("data_x\nloop_\n_p\n_q\n_r\n1 2 3\n4 5\n6 7 8\n");
        assert!(b[1].loops[0].uneven);
        assert_eq!(cells(&b[1].loops[0]), [vec!["1", "2", "3"], vec!["4", "5"], vec!["6", "7", "8"]]);
    }

    #[test]
    fn operations_without_quotes() {
        let b = read("data_x\nloop_\n_op_id\n_op_xyz\n1 x, y, z\n2 -x, y + 1/2, -z + 1/2\n3 -x,-y,-z\n4 x+1/2, -y, z +1/2\n");
        assert_eq!(
            cells(&b[1].loops[0]),
            [["1", "x, y, z"], ["2", "-x, y + 1/2, -z + 1/2"], ["3", "-x,-y,-z"], ["4", "x+1/2, -y, z +1/2"]]
        );
        let b = read("data_x\nloop_\n_op_xyz\nx,y,z\n-x, -y, z\nx, y, z, -1\n");
        assert_eq!(cells(&b[1].loops[0]), [["x,y,z"], ["-x, -y, z"], ["x, y, z, -1"]]);
    }

    #[test]
    fn a_table_of_one_row_may_be_written_without_a_loop() {
        let b = read("data_x\n_p 1\n_q 2\n");
        let t = b[1].table("_p").unwrap();
        assert_eq!(Table::get(&t.rows[0], t.column("_q")), Some("2"));
        assert!(b[1].table("_z").is_none());
    }
}
