const fs = require('fs'), path = require('path'), C = require('../core.js');
C.setTableau(JSON.parse(fs.readFileSync(path.join(__dirname, 'dop853.json'))));
const unpack = j => new C.Ephem({ t0: j.t0, t1: j.t1, bodies: j.bodies.map(b => { const u = Buffer.from(b.b64, 'base64'); return { ...b, data: new Float64Array(u.buffer.slice(u.byteOffset, u.byteOffset + u.length)) }; }) });
let E; exports.eph = tag => { E = E || JSON.parse(fs.readFileSync(path.join(__dirname, 'eph.json'))); return unpack(E[tag]); };
