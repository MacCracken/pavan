# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 1.1.x   | Yes       |
| < 1.1   | No        |

## Scope
Pavan is a computation library with no network access, no file I/O, and no unsafe code.
Relevant issues are panics, unbounded allocations or hangs reachable from public APIs or
deserialized inputs, and silently wrong results.

## Reporting
Report vulnerabilities privately through the repository's GitHub security advisories
("Report a vulnerability"), not in public issues.
