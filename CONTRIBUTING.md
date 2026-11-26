# Contributing

Thank you for helping. Useful contributions right now:

- **An instrument export** you work with (a short anonymised CSV and a note on how it was
  measured), so the importer can support it.
- **A validation spectrum** with independently known colour coordinates.
- Bug reports with the input file, the settings and what you expected.

## Development

```
py -m venv .venv
.venv\Scripts\activate
py -m pip install -e ".[dev]"
py -m pytest
```

If you change `colorlab/synthetic.py`, regenerate the examples with
`py -m colorlab examples` and commit them.

Keep numerical changes covered by a test with a stated tolerance and a source for the
expected value. Do not change reported numbers to make a test pass.

## Support

This is a small research tool maintained on a best-effort basis. Please use GitHub
issues for questions and bugs.
