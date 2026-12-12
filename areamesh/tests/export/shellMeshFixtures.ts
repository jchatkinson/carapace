// Copied from PySees to export the `subdivideShells` parity fixtures (see README.md here); not compiled in Carapace.
import { createHash } from 'node:crypto'
import { mkdirSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { expect } from 'vitest'
import type { Model } from '@/app/types/model'
import { coordsOf, mergeTolerance } from '@/app/lib/editor/draw'
import { isShell } from '@/app/lib/commands/tables'
import type { MeshOptions, MeshResult } from './meshShells'

export function dumpShellMesh(model: Model, elementIds: number[], opt: MeshOptions, r: MeshResult) {
  const dir = process.env.SHELLMESH_DUMP
  if (!dir) return
  const nodeIds = [...model.nodes.keys()], nodeIdx = new Map(nodeIds.map((id, i) => [id, i])), first = model.nextIds.node
  const idx = (id: number) => nodeIdx.get(id) ?? nodeIds.length + (id - first)
  const has = (ids: number[]) => ids.every((n) => model.nodes.has(n))
  const sources = elementIds.map((id) => model.elements.get(id)).filter((e) => !!e && isShell(e.eleType) && has(e.nodes))
  const selected = new Set(sources.map((e) => e!.id))
  const members = [...model.elements.values()].filter((e) => !selected.has(e.id) && e.nodes.length === 2 && has(e.nodes))
  const others = [...model.elements.values()].filter((e) => !selected.has(e.id) && isShell(e.eleType) && has(e.nodes))
  const input = {
    points: nodeIds.map((id) => coordsOf(model.nodes.get(id)!)),
    shells: sources.map((e) => e!.nodes.map((n) => nodeIdx.get(n)!)),
    members: members.map((e) => e.nodes.map((n) => nodeIdx.get(n)!)),
    others: others.map((e) => e.nodes.map((n) => nodeIdx.get(n)!)),
    mode: opt.mode, n: opt.n, size: opt.size, shape: opt.shape, connect: opt.connect,
    ndm: model.config?.ndm ?? 3,
    tolerance: mergeTolerance(model) * 10, mergeTolerance: mergeTolerance(model),
  }
  const m = r.model
  // r.elements is grouped by source, each group led by the part that kept the source's id: the creation order.
  const sourceIdx = new Map(sources.map((e, i) => [e!.id, i]))
  const elements: { shell: number; corners: number[] }[] = []
  let current = -1
  for (const id of r.elements) {
    current = sourceIdx.get(id) ?? current
    elements.push({ shell: current, corners: m.elements.get(id)!.nodes.map(idx) })
  }
  // Split members: the first piece keeps the member's id, later ones are new 2-node elements in id order.
  const memberIdx = new Map(members.map((e, i) => [e.id, i]))
  const newTwo = [...m.elements.values()].filter((x) => !model.elements.has(x.id) && !r.elements.includes(x.id)).sort((a, b) => a.id - b.id)
  const splits: { member: number; chain: number[] }[] = []
  let k = 0
  for (const e of members) {
    const cur = m.elements.get(e.id)!
    if (cur.nodes[1] === e.nodes[1] && cur.nodes[0] === e.nodes[0]) continue
    const chain = [cur.nodes[0], cur.nodes[1]]
    while (k < newTwo.length && newTwo[k].nodes[0] === chain[chain.length - 1]) chain.push(newTwo[k++].nodes[1])
    splits.push({ member: memberIdx.get(e.id)!, chain: chain.map(idx) })
  }
  if (k !== newTwo.length) throw new Error('split pieces not recovered')
  const newNodes = [...m.nodes.values()].filter((n) => !model.nodes.has(n.id)).sort((a, b) => a.id - b.id)
  newNodes.forEach((n, i) => { if (idx(n.id) !== nodeIds.length + i) throw new Error('node ids not contiguous') })
  const expected = { nodes: newNodes.map((n) => coordsOf(n)), elements, splits, hanging: r.hanging }
  const body = JSON.stringify({ input, expected })
  const hash = createHash('sha1').update(body).digest('hex').slice(0, 10)
  const test = (expect.getState().testPath ?? 'unknown').split('/').pop()!.replace(/\.test\.tsx?$/, '')
  const name = `${test}--${(expect.getState().currentTestName ?? '').replace(/[^A-Za-z0-9]+/g, '-').replace(/^-|-$/g, '').slice(0, 60)}--${hash}`
  mkdirSync(dir, { recursive: true })
  writeFileSync(join(dir, `${name}.json`), JSON.stringify({ source: `${expect.getState().testPath?.split('/src/')[1]} > ${expect.getState().currentTestName}`, input, expected }))
}
