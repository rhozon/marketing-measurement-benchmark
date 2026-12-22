// `node --test tests/js/` hands this folder to Node as a module (Node 24 does not search a folder
// argument for test files), so the folder's index loads every *.test.js in it.
'use strict';
const fs = require('node:fs');
const path = require('node:path');
for (const f of fs.readdirSync(__dirname).filter((x) => x.endsWith('.test.js')).sort()) require(path.join(__dirname, f));
