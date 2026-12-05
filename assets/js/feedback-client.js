import { FEEDBACK_CONFIG } from "./feedback-config.js";

export const feedbackReady = Boolean(
  /^https:\/\/[a-z0-9-]+\.supabase\.co\/functions\/v1\/feedback-api$/.test(FEEDBACK_CONFIG.functionUrl) &&
  /^https:\/\/[a-z0-9-]+\.supabase\.co$/.test(FEEDBACK_CONFIG.supabaseUrl) &&
  FEEDBACK_CONFIG.publishableKey.startsWith("sb_publishable_")
);

// The server retains its own independent write-enable secret. Never rely
// on this UI flag for actual authorization or write protection.
export const feedbackPostingEnabled = feedbackReady && FEEDBACK_CONFIG.postingEnabled === true;

export function feedbackClientId() {
  const key = "hafs-feedback-client-id";
  try {
    let value = localStorage.getItem(key);
    if (!value) {
      value = crypto.randomUUID();
      localStorage.setItem(key, value);
    }
    return value;
  } catch {
    if (!window.__feedbackTemporaryClientId) window.__feedbackTemporaryClientId = crypto.randomUUID();
    return window.__feedbackTemporaryClientId;
  }
}

async function fetchWithTimeout(url, init, timeoutMs = 12000) {
  const controller = new AbortController();
  const timer = setTimeout(() => controller.abort(), timeoutMs);
  try {
    return await fetch(url, { ...init, signal: controller.signal });
  } catch (error) {
    if (error && error.name === "AbortError") {
      throw new Error("응답이 늦어지고 있어요. 잠시 후 게시판을 확인해 주세요.");
    }
    throw error;
  } finally {
    clearTimeout(timer);
  }
}

async function responseJson(res) {
  let data = {};
  try { data = await res.json(); } catch { /* generic failure below */ }
  if (!res.ok) throw new Error(data.error || "게시판에 연결하지 못했어요. 인터넷 연결을 확인한 뒤 다시 시도해 주세요.");
  return data;
}

export async function feedbackApi(action, { params = {}, body = null, token = null } = {}) {
  if (!feedbackReady) throw new Error("의견 게시판을 준비하고 있어요. 잠시 후 다시 열어 주세요.");
  const url = new URL(FEEDBACK_CONFIG.functionUrl);
  url.searchParams.set("action", action);
  for (const [key, value] of Object.entries(params)) url.searchParams.set(key, String(value));

  const headers = { apikey: FEEDBACK_CONFIG.publishableKey };
  if (body !== null) headers["Content-Type"] = "application/json";
  if (token) headers.Authorization = "Bearer " + token;
  const res = await fetchWithTimeout(url, {
    method: body === null ? "GET" : "POST",
    headers, body: body === null ? undefined : JSON.stringify(body),
    cache: "no-store",
    credentials: "omit",
  });
  return responseJson(res);
}

export async function teacherLogin(email, password) {
  if (!feedbackReady) throw new Error("의견 게시판을 준비하고 있어요. 잠시 후 다시 열어 주세요.");
  const response = await fetchWithTimeout(FEEDBACK_CONFIG.supabaseUrl + "/auth/v1/token?grant_type=password", {
    method: "POST",
    headers: {
      apikey: FEEDBACK_CONFIG.publishableKey,
      "Content-Type": "application/json",
    },
    body: JSON.stringify({ email, password }),
    cache: "no-store",
    credentials: "omit",
  });
  return responseJson(response);
}
