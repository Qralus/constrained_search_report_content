// Node.js + v86. No network device, no host filesystem mount.
import fs from 'node:fs';
import path from 'node:path';
import {pathToFileURL} from 'node:url';
const [work, dir] = process.argv.slice(2);
const {V86}=await import(pathToFileURL(path.join(work, 'libv86.mjs')).href);
const image=f=>({buffer:Uint8Array.from(fs.readFileSync(f)).buffer});
const emulator=new V86({
    wasm_path:path.join(work,'v86.wasm'),
    memory_size:768*1024*1024,
    bios:image(path.join(dir,'seabios.bin')),
    vga_bios:image(path.join(dir,'vgabios.bin')),
    bzimage:image(path.join(dir,'vmlinuz')),
    initrd:image(path.join(work,'initrd.gz')),
    cmdline:'console=ttyS0,115200n8 rdinit=/init quiet loglevel=4 panic=-1 nokaslr',
    disable_keyboard:true,disable_mouse:true,disable_speaker:true,autostart:true
});
let line='', transfer=false, chunks=[];
emulator.add_listener('serial0-output-byte',byte=>{
    if(byte===13) return;
    if(byte!==10){line+=String.fromCharCode(byte);return;}
    const s=line;line='';
    if(s==='DATA-BEGIN'){console.log(work,'DATA-BEGIN');transfer=true;return;}
    if(s==='DATA-END'){
        fs.writeFileSync(path.join(work,'raw.tar.gz'),Buffer.from(chunks.join(''),'base64'));
        process.exit(0);
    }
    if(transfer){chunks.push(s);if(chunks.length%100000===0)console.log(work,'transfer lines',chunks.length);return;}
    console.log(s);
    if(s==='ERROR' || s.includes('Kernel panic')) process.exit(3);
});
setTimeout(()=>{console.error('VM timed out');process.exit(4)},1760000);
