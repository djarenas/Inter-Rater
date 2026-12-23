# Security policy

## Supported versions

Only the latest release gets fixes. interrater is in beta, so a fix goes
into a new release rather than into older versions.

## Reporting a vulnerability

Please do not open a public issue. Report it privately on GitHub: the
repository's Security tab, then "Report a vulnerability". You will get a
reply within 14 days.

interrater reads YAML (with `yaml.safe_load`) and CSV files and makes no
network calls, so the likeliest problems are in how it reads those files.
