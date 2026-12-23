/// Initialize tracing subscriber for pavan logging.
///
/// Reads the filter from the `PAVAN_LOG` environment variable (default `warn`).
/// If a global subscriber is already installed (by the application or an
/// earlier call), this is a no-op instead of a panic.
pub fn init() {
    use tracing_subscriber::EnvFilter;
    let filter = EnvFilter::try_from_env("PAVAN_LOG").unwrap_or_else(|_| EnvFilter::new("warn"));
    // `try_init` fails only when a global subscriber is already set; keep it.
    let _ = tracing_subscriber::fmt().with_env_filter(filter).try_init();
}

#[cfg(test)]
mod tests {
    #[test]
    fn init_twice_does_not_panic() {
        super::init();
        super::init();
    }
}
