// Copied from PySees to export the parity fixtures (see README.md here); not compiled in Carapace.
import { createHash } from 'node:crypto'
import { mkdirSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { expect } from 'vitest'
import type { ElementEntity, Model } from '@/app/types/model'
import { mergeTolerance } from '@/app/lib/editor/draw'
import { isShell } from '@/app/lib/commands/tables'
import { areaArgs, areaLoops, isArea, v3 } from '@/app/lib/areas'

interface Stage { model: Model; problems: { severity: string; message: string }[]; pieces: Map<number, number[]> }
const isMember = (e: ElementEntity) => e.nodes.length === 2 && (/BeamColumn$/i.test(e.eleType) || /^truss$/i.test(e.eleType))

export function dumpAreaMesh(model: Model, frames: Stage, areas: Stage) {
  const dir = process.env.AREAMESH_DUMP
  if (!dir) return
  const all = [...model.elements.values()]
  const auto = all.filter((e) => isMember(e) && (e.args.autoMesh as { atIntersections?: boolean; maxLength?: number } | undefined))
  if (!all.some((e) => isArea(e.eleType)) && !auto.length) return
  const nodeIds = [...model.nodes.keys()], first = model.nextIds.node
  const nodeIdx = new Map(nodeIds.map((id, i) => [id, i]))
  const idx = (id: number) => nodeIdx.get(id) ?? nodeIds.length + (id - first)
  const has = (e: ElementEntity) => e.nodes.every((n) => model.nodes.has(n))

  const members = all.filter((e) => isMember(e) && has(e)).sort((a, b) => a.id - b.id)
  const memberIdx = new Map(members.map((e, i) => [e.id, i]))
  const splitOf = (e: ElementEntity) => {
    const m = e.args.autoMesh as { atIntersections?: boolean; maxLength?: number } | undefined
    return m && (m.atIntersections || Number(m.maxLength) > 0) ? { atIntersections: !!m.atIntersections, maxLength: Number(m.maxLength) || 0 } : null
  }
  // Areas the client rejects itself (missing node or < 3 corners, wrong section) are not passed.
  const clientProblem = (e: ElementEntity) => {
    const loops = areaLoops(e)
    if (loops[0].length < 3 || !loops.flat().every((n) => model.nodes.has(n))) return true
    const a = areaArgs(e.args)
    if (!(Number(a.meshSize) > 0)) return false
    const sec = model.sections.get(Number(a.secTag))
    return !sec || sec.secType !== 'ElasticMembranePlateSection'
  }
  const areaEls = model.config?.ndm === 3 ? all.filter((e) => isArea(e.eleType)).sort((a, b) => a.id - b.id).filter((e) => !clientProblem(e)) : []
  const areaIdx = new Map(areaEls.map((e, i) => [e.id, i]))
  const shells = all.filter((e) => isShell(e.eleType) && has(e))
  const shellIdx = new Map(shells.map((e, i) => [e.id, i]))

  const input = {
    points: nodeIds.map((id) => v3(model.nodes.get(id)!.coords)),
    members: members.map((e) => ({ i: nodeIdx.get(e.nodes[0])!, j: nodeIdx.get(e.nodes[1])!, split: splitOf(e) })),
    areas: areaEls.map((e) => {
      const a = areaArgs(e.args), [outline, ...openings] = areaLoops(e).map((l) => l.map((n) => nodeIdx.get(n)!))
      return { outline, openings, size: Number(a.meshSize) || 0, shape: a.shellType ?? 'quad', angle: a.meshAngle ?? 0 }
    }),
    shells: shells.map((e) => e.nodes.map((n) => nodeIdx.get(n)!)),
    tolerance: mergeTolerance(model) * 10,
  }

  // Expected output, in the order the client allocates ids.
  const fm = frames.model, am = areas.model
  const framePiece = new Map<number, { member: number; piece: number }>()
  const framesOut: { member: number; chain: number[] }[] = []
  for (const [id, ids] of frames.pieces) {
    const member = memberIdx.get(id)!
    ids.forEach((x, k) => framePiece.set(x, { member, piece: k }))
    framesOut.push({ member, chain: [...ids.map((x) => idx(fm.elements.get(x)!.nodes[0])), idx(fm.elements.get(ids[ids.length - 1])!.nodes[1])] })
  }
  const shellsOut: { area: number; corners: number[] }[] = [], splitsOut: { member: number; piece: number; chain: number[] }[] = []
  for (const [id, ids] of areas.pieces) {
    if (areaIdx.has(id)) for (const x of ids) shellsOut.push({ area: areaIdx.get(id)!, corners: am.elements.get(x)!.nodes.map(idx) })
    else {
      const ref = framePiece.get(id) ?? { member: memberIdx.get(id)!, piece: 0 }
      splitsOut.push({ ...ref, chain: [...ids.map((x) => idx(am.elements.get(x)!.nodes[0])), idx(am.elements.get(ids[ids.length - 1])!.nodes[1])] })
    }
  }
  splitsOut.sort((a, b) => (a.piece === 0 ? 0 : 1) - (b.piece === 0 ? 0 : 1) || a.member - b.member || a.piece - b.piece)
  const newNodes = [...am.nodes.values()].filter((n) => !model.nodes.has(n.id)).sort((a, b) => a.id - b.id)
  newNodes.forEach((n, k) => { if (idx(n.id) !== nodeIds.length + k) throw new Error('node ids not contiguous') })

  const problems: Record<string, unknown>[] = []
  const area = (id: string) => areaIdx.get(Number(id))
  for (const p of [...frames.problems, ...areas.problems]) {
    let m: RegExpMatchArray | null
    if ((m = p.message.match(/^Area (\d+).* needs a mesh size\./))) problems.push({ severity: p.severity, kind: 'noSize', area: area(m[1]) })
    else if ((m = p.message.match(/^Area (\d+).* has no area\./))) problems.push({ severity: p.severity, kind: 'noArea', area: area(m[1]) })
    else if ((m = p.message.match(/^Area (\d+).* is not planar/))) problems.push({ severity: p.severity, kind: 'notPlanar', area: area(m[1]) })
    else if ((m = p.message.match(/^Area (\d+) lies in the plane of area (\d+)/))) problems.push({ severity: p.severity, kind: 'angleOverridden', area: area(m[1]), plane: area(m[2]) })
    else if ((m = p.message.match(/^Area (\d+) could not be meshed/))) problems.push({ severity: p.severity, kind: 'selfIntersecting', area: area(m[1]) })
    else if ((m = p.message.match(/^Area (\d+) produced no shells/))) problems.push({ severity: p.severity, kind: 'noShells', area: area(m[1]) })
    else if ((m = p.message.match(/^Shell (\d+) meets an area's mesh with (\d+) node/))) problems.push({ severity: p.severity, kind: 'hangingNodes', shell: shellIdx.get(Number(m[1])), count: Number(m[2]) })
    else if (/has a missing node|needs an ElasticMembranePlateSection|need a 3D model/.test(p.message)) continue
    else throw new Error(`unmapped problem: ${p.message}`)
  }

  const expected = { nodes: newNodes.map((n) => v3(n.coords)), frames: framesOut, shells: shellsOut, splits: splitsOut, problems }
  const body = JSON.stringify({ input, expected })
  const hash = createHash('sha1').update(body).digest('hex').slice(0, 10)
  const test = (expect.getState().testPath ?? 'unknown').split('/').pop()!.replace(/\.test\.tsx?$/, '')
  const name = `${test}--${(expect.getState().currentTestName ?? '').replace(/[^A-Za-z0-9]+/g, '-').replace(/^-|-$/g, '').slice(0, 60)}--${hash}`
  mkdirSync(dir, { recursive: true })
  writeFileSync(join(dir, `${name}.json`), JSON.stringify({ source: `${expect.getState().testPath?.split('/src/')[1]} > ${expect.getState().currentTestName}`, input, expected }))
}
