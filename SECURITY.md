# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 2.0.x   | Yes       |
| 1.1.x (the Rust crate) | No |
| < 1.1   | No        |

## Scope
Pavan is a computation library with no network access and no file I/O. With `PAVAN_LOGGING` it reads the
environment variable `PAVAN_LOG`. Cyrius has no borrow checker, so memory errors count: reads or writes
outside a buffer, use after free, crashes, unbounded allocations or hangs reachable from public functions or
from JSON, and silently wrong results. `cyrius fuzz --poison=ab --bounds` covers every function and reader.

## Reporting
Report vulnerabilities privately through the repository's GitHub security advisories
("Report a vulnerability"), not in public issues.
