# Privacy and release checklist

Complete this checklist before every push.

- [ ] No raw or processed sequencing data are staged.
- [ ] No real sample identifiers, collection coordinates, or restricted metadata are staged.
- [ ] No absolute paths reveal usernames, server names, storage layout, or project accounts.
- [ ] No tokens, passwords, private keys, cookies, or environment files are staged.
- [ ] No scheduler logs, shell history, notebooks with embedded outputs, or temporary files are staged.
- [ ] Example files contain only neutral placeholders or openly licensed public data.
- [ ] Imported code has compatible licensing and clear attribution.
- [ ] Software versions, parameters, and reference accessions are documented.
- [ ] A dry run or miniature test has passed.
- [ ] `git diff --cached` has been reviewed line by line.

Recommended secret scanning before publication:

```bash
gitleaks git --staged
```

If sensitive content was committed, stop. Removing it in a later commit is not sufficient because it remains in Git history; clean the history before pushing.

