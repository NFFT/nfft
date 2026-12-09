import { DecisionError } from './core/errors.js';
import type { ProviderAnswer } from './providers/types.js';
import type { QuestionPlan } from './questions.js';
import type { Answer, BooleanAnswer, ChoiceAnswer, RefusalAnswer, ScoreAnswer } from './types.js';

/** Tolerance for probabilities that drift slightly outside [0, 1] through rounding. */
const EPSILON = 1e-6;

export interface FinalizeContext {
  provider: string;
  model: string;
  allowRefusals: boolean;
  warnings: string[];
}

function bad(ctx: FinalizeContext, message: string): DecisionError {
  return new DecisionError({
    code: 'invalid_response',
    message: `${ctx.provider}: ${message}`,
    provider: ctx.provider,
    model: ctx.model,
    // Deterministic for this response; the next target is the better bet.
    retryable: false,
  });
}

/** Own-property lookup: ids and option values are user data and may shadow Object.prototype keys. */
function own<T>(record: Readonly<Record<string, T>>, key: string): T | undefined {
  return Object.hasOwn(record, key) ? record[key] : undefined;
}

function probability(ctx: FinalizeContext, value: unknown, where: string): number {
  if (typeof value !== 'number' || !Number.isFinite(value) || value < -EPSILON || value > 1 + EPSILON) {
    throw bad(ctx, `${where}: expected a probability in [0, 1], got ${JSON.stringify(value)}`);
  }
  return Math.min(1, Math.max(0, value));
}

function optionalConfidence(value: number | undefined): { providerConfidence?: number } {
  return typeof value === 'number' && Number.isFinite(value) ? { providerConfidence: value } : {};
}

/**
 * Converts raw provider answers into the public answer model, uniformly for
 * every provider: argmax, a comparable `confidence` (probability of the most
 * likely outcome), completed distributions, and range validation.
 */
export function finalizeAnswers(
  plan: readonly QuestionPlan[],
  raw: Readonly<Record<string, ProviderAnswer>>,
  ctx: FinalizeContext,
): { answers: Record<string, Answer | RefusalAnswer>; refusals: string[] } {
  try {
    return finalize(plan, raw, ctx);
  } catch (error) {
    if (error instanceof DecisionError) throw error;
    // A shape no check foresaw (a custom provider's answers are not validated
    // up front): still the provider's malformed answer, not a network failure.
    throw bad(ctx, `malformed answers (${error instanceof Error ? error.message : String(error)})`);
  }
}

function finalize(
  plan: readonly QuestionPlan[],
  raw: Readonly<Record<string, ProviderAnswer>>,
  ctx: FinalizeContext,
): { answers: Record<string, Answer | RefusalAnswer>; refusals: string[] } {
  const answers: Record<string, Answer | RefusalAnswer> = {};
  const refusals: string[] = [];

  const refuse = (id: string, reason?: string): void => {
    if (!ctx.allowRefusals) {
      throw new DecisionError({
        code: 'content_blocked',
        message: `${ctx.provider} refused to answer question "${id}"${reason ? `: ${reason}` : ''}`,
        provider: ctx.provider,
        model: ctx.model,
      });
    }
    refusals.push(id);
    answers[id] = reason ? { type: 'refusal', reason } : { type: 'refusal' };
  };

  for (const item of plan) {
    if (item.type === 'multi') {
      const probabilities: Record<string, number> = {};
      let refused: string | undefined;
      for (const [subId, value] of item.parts) {
        const sub = own(raw, subId);
        if (!sub) throw bad(ctx, `missing answer for question "${item.id}" option "${value}"`);
        if (sub.type === 'refusal') {
          refused = sub.reason ?? '';
          break;
        }
        if (sub.type !== 'boolean') throw bad(ctx, `expected a boolean answer for "${item.id}" option "${value}", got ${sub.type}`);
        probabilities[value] = probability(ctx, sub.probability, `${item.id}.${value}`);
      }
      if (refused !== undefined) {
        refuse(item.id, refused || undefined);
        continue;
      }
      const selected = item.parts
        .map(([, value]) => value)
        .filter((value) => (probabilities[value] ?? 0) >= item.threshold)
        .sort((a, b) => (probabilities[b] ?? 0) - (probabilities[a] ?? 0));
      answers[item.id] = { type: 'multi', selected, probabilities };
      continue;
    }

    const answer = own(raw, item.id);
    if (!answer) throw bad(ctx, `missing answer for question "${item.id}"`);
    if (answer.type === 'refusal') {
      refuse(item.id, answer.reason);
      continue;
    }
    if (answer.type !== item.type) {
      throw bad(ctx, `question "${item.id}" expected a ${item.type} answer, got ${answer.type}`);
    }

    if (answer.type === 'boolean') {
      const p = probability(ctx, answer.probability, item.id);
      const result: BooleanAnswer = {
        type: 'boolean',
        probability: p,
        value: p >= 0.5,
        confidence: Math.max(p, 1 - p),
        ...optionalConfidence(answer.providerConfidence),
      };
      answers[item.id] = result;
    } else if (answer.type === 'choice' && item.question.type === 'choice') {
      const options = item.question.options.map((o) => o.value);
      const given: unknown = answer.probabilities;
      if (typeof given !== 'object' || given === null || Array.isArray(given)) {
        throw bad(ctx, `question "${item.id}": choice answer has no probabilities object`);
      }
      const known = new Set(options);
      const probabilities: Record<string, number> = {};
      let present = 0;
      for (const value of options) {
        const p = own(answer.probabilities, value);
        if (p === undefined) {
          probabilities[value] = 0;
        } else {
          probabilities[value] = probability(ctx, p, `${item.id}.${value}`);
          present++;
        }
      }
      const unknown = Object.keys(answer.probabilities).filter((k) => !known.has(k));
      // An unknown option more likely than every requested one means the
      // answer is about something else: reject it rather than promote a
      // runner-up. Small leftovers on unknown keys only warn.
      // A loop, not Math.max(...): option lists may be long (limits can raise them).
      let topKnown = 0;
      for (const v of options) topKnown = Math.max(topKnown, probabilities[v] ?? 0);
      const outranking = unknown.find((k) => {
        const p = own(answer.probabilities, k);
        return typeof p === 'number' && p > topKnown;
      });
      if (outranking !== undefined) {
        throw bad(ctx, `question "${item.id}": most likely answer ${JSON.stringify(outranking)} is not one of the options`);
      }
      if (unknown.length) ctx.warnings.push(`question "${item.id}": ignored unknown options ${unknown.map((u) => JSON.stringify(u)).join(', ')}`);
      if (present > 0 && options.every((v) => probabilities[v] === 0)) {
        throw bad(ctx, `question "${item.id}": choice distribution is empty`);
      }
      if (present === 0) {
        // A bare winner without a distribution is not a calibrated answer;
        // inventing 100% certainty would mislead thresholds and escalation.
        throw bad(ctx, `question "${item.id}": no probabilities for any requested option`);
      }
      const choice = argmax(options, (v) => probabilities[v] ?? 0, answer.choice);
      const result: ChoiceAnswer = {
        type: 'choice',
        choice,
        confidence: probabilities[choice] ?? 0,
        probabilities,
        ...optionalConfidence(answer.providerConfidence),
      };
      answers[item.id] = result;
    } else if (answer.type === 'score' && item.question.type === 'score') {
      const levels = item.question.levels;
      // A typed array (a custom provider passing on a model's softmax output) is fine too.
      const given: unknown = answer.probabilities;
      const list = ArrayBuffer.isView(given) && !(given instanceof DataView) ? Array.from(given as Float64Array) : given;
      if (!Array.isArray(list)) {
        throw bad(ctx, `question "${item.id}": score answer has no probabilities array`);
      }
      if (list.length > levels.length) {
        throw bad(ctx, `question "${item.id}": ${list.length} level probabilities for ${levels.length} levels`);
      }
      const probabilities = levels.map((_, i) => {
        const p = list[i] as unknown;
        return p === undefined ? 0 : probability(ctx, p, `${item.id}[${i}]`);
      });
      const total = probabilities.reduce((a, b) => a + b, 0);
      if (total <= 0) throw bad(ctx, `question "${item.id}": score distribution is empty`);
      const indices = levels.map((_, i) => i);
      const level = argmax(indices, (i) => probabilities[i] ?? 0);
      let score = answer.score;
      if (score === undefined || !Number.isFinite(score)) {
        score = probabilities.reduce((acc, p, i) => acc + p * i, 0) / total;
      } else if (score < -EPSILON || score > levels.length - 1 + EPSILON) {
        throw bad(ctx, `question "${item.id}": score ${score} outside 0..${levels.length - 1}`);
      }
      const result: ScoreAnswer = {
        type: 'score',
        score: Math.min(levels.length - 1, Math.max(0, score)),
        level,
        label: levels[level]!.label,
        confidence: probabilities[level] ?? 0,
        probabilities,
        ...optionalConfidence(answer.providerConfidence),
      };
      answers[item.id] = result;
    } else {
      throw bad(ctx, `question "${item.id}": unexpected answer shape`);
    }
  }
  return { answers, refusals };
}

/** Index/key with the highest score; ties go to `preferred` if it is tied, else the first. */
function argmax<T>(items: readonly T[], score: (item: T) => number, preferred?: T): T {
  let best = items[0] as T;
  let bestScore = score(best);
  for (const item of items.slice(1)) {
    const s = score(item);
    if (s > bestScore) {
      best = item;
      bestScore = s;
    }
  }
  if (preferred !== undefined && items.includes(preferred) && score(preferred) === bestScore) return preferred;
  return best;
}
