# HATKit code style

Every code file starts with a header block, and every function documents itself. The format follows the `newpy.sh` / `newsh.sh` scaffolds in Admin_tools, without the signature block (signing stays in Admin_tools).

## Python

```python
#!/usr/bin/env python3            # executables only
"""
FileName: example.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    What the file does and why, in a few lines.

Params:                           # executables: command-line arguments
    -i, --inputFile (required) : input table.

Script Requirements:
    pandas, numpy

Associated Package:
    HATKit

First version: YYYY-MM-DD
Revised YYYY-MM-DD: what changed   # one line per revision, newest last

Usage:
    ./example.py -i <inputFile> [--debug]
"""
```

Function docstrings use only the sections that apply:

```python
def function(a, b=None):
    """
    One-paragraph description.

    Params:
        - a (str): what it is.
        - b (int): what it is. Default None.

    Function Calls:
        - helper(): why it is called.

    Returns:
        - name (type): what comes back.

    Results:
        - out.tsv (file): files written or other side effects.
    """
```

## Bash

```bash
#!/bin/bash

#FileName: example.sh
#
#Author: Christopher M. Rogers (https://github.com/RogersChrisM/)
#
#Description:
#    What the script does.
#
#Params:
#    <input>  : what it is.
#
#Script Requirements:
#    bedtools
#
#Associated Package:
#    HATKit
#
#First version: YYYY-MM-DD
#Revised YYYY-MM-DD: what changed
#
#Usage:
#    example.sh <input>
```

Functions open with a no-op docstring (no single quotes inside it):

```bash
function_name() {
    : '
    function_name(): description.

    arguments:
        $1  what it is

    [Result(s)/Returns]:
        what it prints, returns or writes
    '
    ...
}
```

## Scope

New and rewritten code follows this format. Code archived unchanged (HATKit v1.0 pipeline scripts, `tools/diffExpress_analysis_v4.py`, the private code archive) keeps its original form.
