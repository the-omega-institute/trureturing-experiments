mod policy;

use clap::{Parser, ValueEnum};
use rusqlite::{Connection, OpenFlags, params_from_iter, types::ValueRef};
use serde_json::{Map, Value, json};
use std::env;
use std::error::Error;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

#[derive(Clone, ValueEnum)]
enum Status {
    Running,
    Interrupted,
    Failed,
    Completed,
}

#[derive(Parser)]
#[command(version, infer_long_args = true, args_override_self = true)]
/// Read the GPU5040 SQLite registry and print its recorded trials and results.
struct Options {
    #[arg(long)]
    history_db: Option<PathBuf>,
    #[arg(long, value_enum)]
    status: Option<Status>,
    #[arg(long, allow_negative_numbers = true)]
    dimension: Option<i64>,
    #[arg(long, default_value_t = 100, allow_negative_numbers = true)]
    limit: i64,
}

fn external_path(path: &Path) -> Result<PathBuf> {
    let expanded = if let Ok(rest) = path.strip_prefix("~") {
        env::home_dir()
            .ok_or("home directory unavailable")?
            .join(rest)
    } else {
        path.to_owned()
    };
    let resolved = soft_canonicalize::soft_canonicalize(expanded)?;
    if resolved
        .ancestors()
        .any(|parent| parent.join(".git").exists())
    {
        return Err("runtime files must be external to repository trees".into());
    }
    Ok(resolved)
}

fn database_path(options: &Options) -> Result<PathBuf> {
    let root = match env::var_os("GPU5040_SHARED_ROOT") {
        Some(root) => PathBuf::from(root),
        None => {
            let state = env::var_os("XDG_STATE_HOME")
                .map(PathBuf::from)
                .or_else(|| env::home_dir().map(|h| h.join(".local/state")))
                .ok_or("home directory unavailable")?;
            state.join("gpu5040")
        }
    };
    // The original command evaluates its shared root while constructing the parser defaults.
    let default = external_path(&root)?.join("history.sqlite3");
    external_path(options.history_db.as_deref().unwrap_or(&default))
}

fn table_rows(db: &Connection, table: &str, options: &Options) -> Result<Value> {
    let mut params = Vec::new();
    let mask = policy::filter_plan(
        table == "trials",
        options.status.is_some(),
        options.dimension.is_some(),
    );
    let mut clauses = Vec::new();
    if mask & 1 != 0 {
        let status = options
            .status
            .as_ref()
            .unwrap()
            .to_possible_value()
            .unwrap();
        clauses.push("status = ?");
        params.push(rusqlite::types::Value::Text(status.get_name().to_owned()));
    }
    if mask & 2 != 0 {
        // Schema v1 stores the descriptor as canonical JSON. Its original reader searches this literal.
        clauses.push("descriptor LIKE ?");
        params.push(rusqlite::types::Value::Text(format!(
            "%\"dimension\":{},%",
            options.dimension.unwrap()
        )));
    }
    let condition = if clauses.is_empty() {
        String::new()
    } else {
        format!(" WHERE {}", clauses.join(" AND "))
    };
    let mut query = db.prepare(&format!(
        "SELECT * FROM {table}{condition} ORDER BY rowid DESC LIMIT ?"
    ))?;
    params.push(rusqlite::types::Value::Integer(options.limit));
    let columns: Vec<String> = query
        .column_names()
        .into_iter()
        .map(str::to_owned)
        .collect();
    let mut rows = query.query(params_from_iter(params))?;
    let mut result = Vec::new();
    while let Some(row) = rows.next()? {
        let mut item = Map::new();
        for (index, name) in columns.iter().enumerate() {
            let field = match row.get_ref(index)? {
                ValueRef::Null => Value::Null,
                ValueRef::Integer(n) => json!(n),
                ValueRef::Real(n) if n.is_finite() => json!(n),
                ValueRef::Text(t) => {
                    let text = std::str::from_utf8(t)?;
                    match name.as_str() {
                        "descriptor" | "summary" | "provenance" | "metrics" | "result"
                        | "evidence" => serde_json::from_str(text)?,
                        _ => Value::String(text.to_owned()),
                    }
                }
                _ => return Err("invalid value in a history record".into()),
            };
            item.insert(name.clone(), field);
        }
        result.push(Value::Object(item));
    }
    Ok(Value::Array(result))
}

fn read_history(options: Options) -> Result<()> {
    if !policy::positive_limit(options.limit) {
        return Err("limit must be positive".into());
    }
    let path = database_path(&options)?;
    let mut result = Map::new();
    result.insert("history_db".into(), json!(path));
    let db = if path.try_exists()? {
        let conn = Connection::open_with_flags(&path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
        conn.busy_timeout(std::time::Duration::from_secs(30))?;
        let version: i64 = conn.pragma_query_value(None, "user_version", |row| row.get(0))?;
        if !policy::supported_schema(version) {
            return Err("unsupported history schema".into());
        }
        Some(conn)
    } else {
        None
    };
    for table in ["trials", "champions", "verifications", "legacy_imports"] {
        let values = match &db {
            Some(conn) => table_rows(conn, table, &options)?,
            None => Value::Array(Vec::new()),
        };
        result.insert(table.into(), values);
    }
    let mut out = io::stdout().lock();
    // The historical reader emits ASCII JSON, including surrogate pairs for non-BMP text.
    for ch in serde_json::to_string_pretty(&result)?.chars() {
        if ch.is_ascii() && ch != '\u{7f}' {
            out.write_all(&[ch as u8])?;
        } else {
            for unit in ch.encode_utf16(&mut [0; 2]) {
                write!(out, "\\u{unit:04x}")?;
            }
        }
    }
    writeln!(out)?;
    Ok(())
}

fn main() -> ExitCode {
    match read_history(Options::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("history error: {e}");
            ExitCode::from(2)
        }
    }
}
