import { DecisionError } from './core/errors.js';
import { checkOptionKeys, keysOf, show } from './core/options.js';
import type { PreparedQuestion, PreparedRequest, ProviderLimits } from './providers/types.js';
import type {
  BooleanQuestion,
  ChoiceQuestion,
  DecisionInput,
  InputPart,
  LevelSpec,
  Modality,
  MultiQuestion,
  OptionSpec,
  Question,
  QuestionSet,
  ScoreQuestion,
} from './types.js';

// ---------------------------------------------------------------------------
// Builders
// ---------------------------------------------------------------------------

/**
 * Typed question builders. Option values are inferred as literal types, so
 * `answers.team.choice` is typed as `'billing' | 'tech'`, not `string`.
 *
 * @example
 * const questions = {
 *   spam: q.boolean('Is this message spam?'),
 *   team: q.choice('Which team should handle it?', ['billing', 'tech']),
 *   urgency: q.score('How urgent is it?', ['low', 'medium', 'high']),
 *   topics: q.multi('Which topics are mentioned?', ['pricing', 'bug', 'praise']),
 * };
 */
export const q = {
  boolean(
    instructions: string,
    criteria: { trueDescription?: string; falseDescription?: string } = {},
  ): BooleanQuestion {
    return { type: 'boolean', instructions, ...criteria };
  },

  choice<const V extends string>(
    instructions: string,
    options: readonly (V | OptionSpec<V>)[],
  ): ChoiceQuestion<V> {
    return { type: 'choice', instructions, options };
  },

  score<const L extends string>(instructions: string, levels: readonly (L | LevelSpec<L>)[]): ScoreQuestion<L> {
    return { type: 'score', instructions, levels };
  },

  multi<const V extends string>(
    instructions: string,
    options: readonly (V | OptionSpec<V>)[],
    settings: { threshold?: number } = {},
  ): MultiQuestion<V> {
    return { type: 'multi', instructions, options, ...settings };
  },
};

// ---------------------------------------------------------------------------
// Preparation (validation + normalization + multi expansion)
// ---------------------------------------------------------------------------

/** How each caller question maps onto prepared (wire-level) questions. */
export type QuestionPlan =
  | { type: 'boolean' | 'choice' | 'score'; id: string; question: PreparedQuestion }
  | {
      type: 'multi';
      id: string;
      threshold: number;
      /** One prepared boolean per option: [subId, optionValue]. */
      parts: Array<readonly [subId: string, value: string]>;
    };

export interface Prepared {
  request: PreparedRequest;
  plan: QuestionPlan[];
  /** Input modalities used, for capability checks. */
  modalities: Set<Modality>;
}

const CONTROL_OR_EDGE_SPACE = /[\u0000-\u001f\u007f]|^\s|\s$/;

// Keys accepted at runtime (see checkOptionKeys); keysOf keeps them in step with the types.
const QUESTION_KEYS: Record<Question['type'], readonly string[]> = {
  boolean: keysOf<BooleanQuestion>()(['type', 'instructions', 'trueDescription', 'falseDescription']),
  choice: keysOf<ChoiceQuestion>()(['type', 'instructions', 'options']),
  score: keysOf<ScoreQuestion>()(['type', 'instructions', 'levels']),
  multi: keysOf<MultiQuestion>()(['type', 'instructions', 'options', 'threshold']),
};
const OPTION_SPEC_KEYS = keysOf<OptionSpec>()(['value', 'description']);
const LEVEL_SPEC_KEYS = keysOf<LevelSpec>()(['label', 'description']);

/** `{ a: q.boolean(…), b: q.choice(…) }` passed where one question belongs. */
function looksLikeQuestionSet(value: object): boolean {
  const entries = Object.values(value);
  return entries.length > 0 && entries.every((v) => typeof v === 'object' && v !== null && typeof (v as { type?: unknown }).type === 'string');
}

function invalid(message: string): DecisionError {
  return new DecisionError({ code: 'invalid_request', message });
}

export function normalizeOptions(raw: readonly (string | OptionSpec)[] | undefined, where: string): OptionSpec[] {
  if (!Array.isArray(raw)) throw invalid(`${where}: options must be an array`);
  const seen = new Set<string>();
  return raw.map((entry, i) => {
    if (typeof entry !== 'string' && (typeof entry !== 'object' || entry === null)) {
      throw invalid(`${where}: option #${i} must be a string or { value, description }`);
    }
    if (typeof entry === 'object') checkOptionKeys(`${where}: option #${i}`, entry, OPTION_SPEC_KEYS, { code: 'invalid_request' });
    const option: OptionSpec = typeof entry === 'string' ? { value: entry } : { ...entry };
    if (typeof option.value !== 'string' || option.value.length === 0) {
      throw invalid(`${where}: option #${i} must have a non-empty string value`);
    }
    if (CONTROL_OR_EDGE_SPACE.test(option.value)) {
      throw invalid(`${where}: option "${option.value}" must not contain control characters or leading/trailing whitespace`);
    }
    if (option.value === '__proto__') throw invalid(`${where}: "__proto__" is reserved and cannot be an option value`);
    if (seen.has(option.value)) throw invalid(`${where}: duplicate option "${option.value}"`);
    seen.add(option.value);
    checkDescription(option.description, `${where}: option "${option.value}"`);
    if (option.description === undefined || option.description === '') delete option.description;
    return option;
  });
}

export function normalizeLevels(raw: readonly (string | LevelSpec)[] | undefined, where: string): LevelSpec[] {
  if (!Array.isArray(raw)) throw invalid(`${where}: levels must be an array`);
  const seen = new Set<string>();
  return raw.map((entry, i) => {
    if (typeof entry !== 'string' && (typeof entry !== 'object' || entry === null)) {
      throw invalid(`${where}: level #${i} must be a string or { label, description }`);
    }
    if (typeof entry === 'object') checkOptionKeys(`${where}: level #${i}`, entry, LEVEL_SPEC_KEYS, { code: 'invalid_request' });
    const level: LevelSpec = typeof entry === 'string' ? { label: entry } : { ...entry };
    if (typeof level.label !== 'string' || level.label.trim() === '') {
      throw invalid(`${where}: level #${i} must have a non-empty label`);
    }
    // Answers may name a level by its label (and results report it): it must be unambiguous.
    if (seen.has(level.label)) throw invalid(`${where}: duplicate level "${level.label}"`);
    seen.add(level.label);
    checkDescription(level.description, `${where}: level "${level.label}"`);
    if (level.description === undefined || level.description === '') delete level.description;
    return level;
  });
}

function checkDescription(description: unknown, where: string): void {
  if (description !== undefined && typeof description !== 'string') throw invalid(`${where}: description must be a string, got ${show(description)}`);
}

function normalizeInput(input: DecisionInput): InputPart[] {
  if (typeof input === 'string') {
    if (input.trim() === '') throw invalid('input must not be empty');
    return [{ type: 'text', text: input }];
  }
  if (!Array.isArray(input) || input.length === 0) throw invalid('input must be a non-empty string or array of parts');
  // Like an empty string: only blank text parts leave nothing to decide about.
  if (input.every((part) => part?.type === 'text' && typeof part.text === 'string' && part.text.trim() === '')) {
    throw invalid('input must not be empty (every part is blank text)');
  }
  return input.map((part, i) => {
    switch (part?.type) {
      case 'text':
        if (typeof part.text !== 'string') throw invalid(`input[${i}]: text part needs a string \`text\``);
        return part;
      case 'json':
        if (part.data === undefined) throw invalid(`input[${i}]: json part needs \`data\``);
        return part;
      case 'image':
      case 'audio':
      case 'video':
      case 'document': {
        if (part.data != null && typeof part.data !== 'string' && !(part.data instanceof Uint8Array)) {
          const hint = part.data instanceof ArrayBuffer ? ' (wrap an ArrayBuffer: new Uint8Array(buffer))' : '';
          throw invalid(`input[${i}]: ${part.type} data must be a base64 string, a data: URL or a Uint8Array${hint}, got ${show(part.data)}`);
        }
        if (part.mimeType !== undefined && typeof part.mimeType !== 'string') {
          throw invalid(`input[${i}]: mimeType must be a string such as "image/png", got ${show(part.mimeType)}`);
        }
        const hasData = part.data != null && part.data.length > 0; // null, '' or empty bytes = absent
        const hasUrl = typeof part.url === 'string' && part.url !== '';
        if (hasData === hasUrl) throw invalid(`input[${i}]: ${part.type} part needs exactly one of \`data\` or \`url\``);
        // Drop the empty one, so adapters and limit checks see exactly one source.
        const { data, url, ...rest } = part;
        return hasData ? { ...rest, data: data! } : { ...rest, url: url! };
      }
      default:
        throw invalid(`input[${i}]: unknown part type ${JSON.stringify((part as { type?: unknown })?.type)}`);
    }
  });
}

function requireInstructions(question: Question, where: string): string {
  if (typeof question.instructions !== 'string' || question.instructions.trim() === '') {
    throw invalid(`${where}: instructions must be a non-empty string`);
  }
  return question.instructions;
}

/**
 * Validates a request and converts it into the provider-facing form.
 * Throws `invalid_request` for problems no provider could accept.
 */
export function prepareRequest(input: DecisionInput, questions: QuestionSet): Prepared {
  if (typeof questions !== 'object' || questions === null || Array.isArray(questions)) {
    throw invalid('questions must be an object keyed by question id');
  }
  const ids = Object.keys(questions);
  if (ids.length === 0) throw invalid('at least one question is required');

  const parts = normalizeInput(input);
  const modalities = new Set<Modality>(parts.map((p) => p.type));
  const prepared: Array<readonly [string, PreparedQuestion]> = [];
  const plan: QuestionPlan[] = [];
  const used = new Set(ids);

  for (const id of ids) {
    const where = `questions.${id}`;
    if (id.trim() === '') throw invalid('question ids must be non-empty');
    if (id === '__proto__') throw invalid('"__proto__" is reserved and cannot be a question id');
    const question = questions[id] as Question;
    if (typeof question !== 'object' || question === null || Array.isArray(question)) {
      throw invalid(`${where}: expected a question object (use the q.* builders)`);
    }
    if ((question as { type?: unknown }).type === undefined && looksLikeQuestionSet(question)) {
      throw invalid(`${where}: expected one question but got a set of questions (${Object.keys(question).join(', ')}); ask() takes one question, decide() takes a set`);
    }
    const type = (question as { type?: unknown }).type;
    // hasOwn: a type such as "constructor" must not find Object.prototype members.
    const known = typeof type === 'string' && Object.hasOwn(QUESTION_KEYS, type) ? QUESTION_KEYS[type as Question['type']] : undefined;
    if (known) checkOptionKeys(where, question, known, { code: 'invalid_request' });
    const instructions = requireInstructions(question, where);
    switch (question?.type) {
      case 'boolean': {
        checkDescription(question.trueDescription, `${where}: trueDescription`);
        checkDescription(question.falseDescription, `${where}: falseDescription`);
        const p: PreparedQuestion = {
          type: 'boolean',
          instructions,
          ...(question.trueDescription ? { trueDescription: question.trueDescription } : {}),
          ...(question.falseDescription ? { falseDescription: question.falseDescription } : {}),
        };
        prepared.push([id, p]);
        plan.push({ type: 'boolean', id, question: p });
        break;
      }
      case 'choice': {
        const options = normalizeOptions(question.options, where);
        if (options.length < 2) throw invalid(`${where}: a choice needs at least 2 options`);
        const p: PreparedQuestion = { type: 'choice', instructions, options };
        prepared.push([id, p]);
        plan.push({ type: 'choice', id, question: p });
        break;
      }
      case 'score': {
        const levels = normalizeLevels(question.levels, where);
        if (levels.length < 2) throw invalid(`${where}: a score needs at least 2 levels`);
        const p: PreparedQuestion = { type: 'score', instructions, levels };
        prepared.push([id, p]);
        plan.push({ type: 'score', id, question: p });
        break;
      }
      case 'multi': {
        const options = normalizeOptions(question.options, where);
        if (options.length < 1) throw invalid(`${where}: a multi question needs at least 1 option`);
        const threshold = question.threshold ?? 0.5;
        if (typeof threshold !== 'number' || !(threshold >= 0 && threshold <= 1)) {
          throw invalid(`${where}: threshold must be a number in [0, 1]`);
        }
        const subParts: Array<readonly [string, string]> = [];
        options.forEach((option, i) => {
          let subId = `${id}[${i}]`;
          while (used.has(subId)) subId = `${subId}_`;
          used.add(subId);
          subParts.push([subId, option.value]);
          prepared.push([subId, { type: 'boolean', instructions: multiOptionInstructions(instructions, option) }]);
        });
        plan.push({ type: 'multi', id, threshold, parts: subParts });
        break;
      }
      default:
        throw invalid(`${where}: unknown question type ${JSON.stringify((question as { type?: unknown })?.type)}`);
    }
  }
  return { request: { input: parts, questions: prepared }, plan, modalities };
}

/** Phrasing used when a multi-label question is expanded into yes/no questions. */
export function multiOptionInstructions(instructions: string, option: OptionSpec): string {
  const detail = option.description ? ` (${option.description})` : '';
  return `${instructions}\nDoes the option "${option.value}"${detail} apply?`;
}

/**
 * Why this target cannot serve the request (an input modality, media URL or
 * image type, or a choice/score size outside its limits), or `undefined` if
 * it can. The router skips the target as `unsupported` with this message.
 * The question count only matters when `maxQuestions` is below 1: the router
 * splits larger requests into chunks.
 */
export function checkLimits(prepared: Prepared, limits: ProviderLimits): string | undefined {
  for (const modality of prepared.modalities) {
    if (!limits.modalities.includes(modality)) return `input modality "${modality}" is not supported`;
  }
  for (const part of prepared.request.input) {
    if (part.type === 'text' || part.type === 'json') continue;
    if (part.url !== undefined && !/^data:/i.test(part.url) && !limits.mediaUrls) {
      return `${part.type} input by URL is not supported (send inline data)`;
    }
    if (part.type === 'image' && limits.imageMimeTypes) {
      const dataUrl = typeof part.data === 'string' ? part.data : part.url;
      const mime = part.mimeType ?? (dataUrl !== undefined ? /^data:([^;,]+)/i.exec(dataUrl)?.[1] : undefined);
      if (mime && !limits.imageMimeTypes.includes(mime.toLowerCase())) {
        return `image type ${mime} is not supported (accepted: ${limits.imageMimeTypes.join(', ')})`;
      }
    }
  }
  for (const [id, question] of prepared.request.questions) {
    if (question.type === 'choice') {
      const n = question.options.length;
      if (n < limits.minChoiceOptions || n > limits.maxChoiceOptions) {
        return `question "${id}" has ${n} options; supported range is ${limits.minChoiceOptions}–${limits.maxChoiceOptions}`;
      }
    } else if (question.type === 'score') {
      const n = question.levels.length;
      if (n < limits.minScoreLevels || n > limits.maxScoreLevels) {
        return `question "${id}" has ${n} levels; supported range is ${limits.minScoreLevels}–${limits.maxScoreLevels}`;
      }
    }
  }
  if (limits.maxQuestions < 1) return 'target accepts no questions';
  return undefined;
}

/**
 * Splits prepared questions into chunks of at most `max`, never splitting the
 * sub-questions of one `multi` question across chunks when avoidable.
 */
export function chunkQuestions(prepared: Prepared, max: number): PreparedRequest[] {
  const all = prepared.request.questions;
  if (all.length <= max) return [prepared.request];
  // Group sub-questions that belong together.
  const groups: Array<Array<readonly [string, PreparedQuestion]>> = [];
  const byId = new Map(all.map((entry) => [entry[0], entry] as const));
  for (const item of prepared.plan) {
    if (item.type === 'multi') groups.push(item.parts.map(([subId]) => byId.get(subId)!));
    else groups.push([byId.get(item.id)!]);
  }
  const chunks: Array<Array<readonly [string, PreparedQuestion]>> = [];
  let current: Array<readonly [string, PreparedQuestion]> = [];
  for (const group of groups) {
    if (group.length > max) {
      // A single multi question larger than the limit must be split itself.
      for (const entry of group) {
        if (current.length >= max) {
          chunks.push(current);
          current = [];
        }
        current.push(entry);
      }
      continue;
    }
    if (current.length + group.length > max) {
      chunks.push(current);
      current = [];
    }
    current.push(...group);
  }
  if (current.length) chunks.push(current);
  return chunks.map((questions) => ({ input: prepared.request.input, questions }));
}
